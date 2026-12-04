// =============================================================================
// PROJECT CHRONO - http://projectchrono.org
//
// Copyright (c) 2014 projectchrono.org
// All rights reserved.
//
// Use of this source code is governed by a BSD-style license that can be found
// in the LICENSE file at the top level of the distribution and at
// http://projectchrono.org/license-chrono.txt.
//
// =============================================================================
// Authors: Wisdom Akpan
// =============================================================================
// One-way coupling: flow (FLM) nodal T/RH  ->  CBL constitutive points
// =============================================================================

#include "chrono_wood/ChWoodCoupling.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "chrono/fea/ChMesh.h"
#include "chrono_wood/ChElementCBLCON.h"
#include "chrono_wood/ChElementCurvilinearBeamBezier.h"

namespace chrono {
namespace wood {

static void CheckSnapshot(const FlowSnapshot& snapshot, int nnodes) {
    if (static_cast<int>(snapshot.size()) != nnodes)
        throw std::runtime_error("[ChWoodCoupling] snapshot has " + std::to_string(snapshot.size()) +
                                 " nodes, flow mesh has " + std::to_string(nnodes));
    for (const auto& q : snapshot)
        if (!std::isfinite(q[0]) || !std::isfinite(q[1]))
            throw std::runtime_error("[ChWoodCoupling] NaN/inf in flow snapshot");
}

// =============================================================================
// Flow geometry
// =============================================================================

void ChWoodCoupling::LoadFlowGeometry(const std::string& flow_mesh_file, const std::string& flow_triangle_file) {
    ClearMechanicalMaps();

    m_npts   = 0;
    m_nnodes = 0;
    m_flow_sites.clear();
    m_triangles.clear();
    m_z_planes.clear();

    m_flow_old.clear();
    m_flow_new.clear();
    m_nsubsteps        = 0;
    m_current_substep  = 0;
    m_flow_step_active = false;

    // topology first: it gives the number of sites per z-plane
    LoadTriangleTopology(flow_triangle_file);
    LoadFlowMeshNodes(flow_mesh_file);
}

// Triangle file:
//     <npts> <ntriangles> <index_base = 0>
//     <i> <j> <k>        (ntriangles rows, 0-based site indices)
void ChWoodCoupling::LoadTriangleTopology(const std::string& filename) {
    std::ifstream in(filename);
    if (!in)
        throw std::runtime_error("[ChWoodCoupling] cannot open " + filename);

    std::string line;
    int ntri = -1;

    while (std::getline(in, line)) {
        const auto first = line.find_first_not_of(" \t\r");
        if (first == std::string::npos || line[first] == '#')
            continue;

        std::istringstream row(line);

        if (ntri < 0) {
            int index_base = -1;
            row >> m_npts >> ntri >> index_base;
            if (m_npts <= 0 || ntri <= 0 || index_base != 0)
                throw std::runtime_error("[ChWoodCoupling] bad first line in " + filename +
                                         " (need: npts ntriangles 0)");
            continue;
        }

        FlowTriangle2D tri;
        row >> tri.site[0] >> tri.site[1] >> tri.site[2];

        const int i = tri.site[0], j = tri.site[1], k = tri.site[2];
        if (!row || std::min({i, j, k}) < 0 || std::max({i, j, k}) >= m_npts || i == j || j == k || i == k)
            throw std::runtime_error("[ChWoodCoupling] bad triangle row: " + line);

        m_triangles.push_back(tri);
    }

    if (ntri < 0 || static_cast<int>(m_triangles.size()) != ntri)
        throw std::runtime_error("[ChWoodCoupling] " + filename + " has " + std::to_string(m_triangles.size()) +
                                 " triangles, header says " + std::to_string(ntri));
}

// Flow mesh (*NODE section of the inp file). Nodes are ordered site by site
// in each z-plane: id = site + layer * npts + 1
void ChWoodCoupling::LoadFlowMeshNodes(const std::string& filename) {
    std::ifstream in(filename);
    if (!in)
        throw std::runtime_error("[ChWoodCoupling] cannot open " + filename);

    struct Node {
        double x, y, z;
    };
    std::vector<Node> nodes;
    std::string line;
    bool in_nodes = false;

    while (std::getline(in, line)) {
        const auto first = line.find_first_not_of(" \t\r");
        if (first == std::string::npos)
            continue;

        if (!in_nodes) {
            std::string key = line.substr(first, 5);
            for (auto& c : key)
                c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
            in_nodes = (key == "*NODE");
            continue;
        }
        if (line[first] == '*')
            break;  // end of the node section

        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line);
        int id;
        Node node;
        if (!(row >> id >> node.x >> node.y >> node.z))
            throw std::runtime_error("[ChWoodCoupling] bad node row in " + filename + ": " + line);
        if (id != static_cast<int>(nodes.size()) + 1)
            throw std::runtime_error("[ChWoodCoupling] flow node ids must be 1, 2, 3, ... (found " +
                                     std::to_string(id) + ")");
        nodes.push_back(node);
    }

    if (nodes.empty())
        throw std::runtime_error("[ChWoodCoupling] no *NODE section in " + filename);

    m_nnodes = static_cast<int>(nodes.size());
    if (m_nnodes % m_npts != 0)
        throw std::runtime_error("[ChWoodCoupling] " + std::to_string(m_nnodes) + " flow nodes is not a multiple of " +
                                 std::to_string(m_npts) + " sites");

    const int nlayers = m_nnodes / m_npts;
    if (nlayers < 2)
        throw std::runtime_error("[ChWoodCoupling] flow mesh needs at least two z-planes");

    // geometric tolerance relative to the model size
    double scale = 1.0;
    for (const auto& n : nodes)
        scale = std::max({scale, std::abs(n.x), std::abs(n.y), std::abs(n.z)});
    const double tol = 1.0e-12 * scale;

    // sites from the first z-plane, then check every other plane repeats them
    m_flow_sites.resize(m_npts);
    for (int s = 0; s < m_npts; ++s)
        m_flow_sites[s] = {nodes[s].x, nodes[s].y};

    m_z_planes.resize(nlayers);
    for (int layer = 0; layer < nlayers; ++layer) {
        const double z = nodes[layer * m_npts].z;
        m_z_planes[layer] = z;

        for (int s = 0; s < m_npts; ++s) {
            const Node& n = nodes[s + layer * m_npts];
            if (std::abs(n.z - z) > tol || std::abs(n.x - m_flow_sites[s].x) > tol ||
                std::abs(n.y - m_flow_sites[s].y) > tol)
                throw std::runtime_error("[ChWoodCoupling] z-plane " + std::to_string(layer) +
                 " is not a flat copy of the first plane (site " + std::to_string(s) + ")");
        }
        if (layer > 0 && !(z > m_z_planes[layer - 1] + tol))
            throw std::runtime_error("[ChWoodCoupling] z-planes must be in increasing z");
    }
}

// =============================================================================
// Point location
// =============================================================================

// Barycentric coordinates of (x,y) in a triangle, false if the triangle is degenerate
bool ChWoodCoupling::ComputeBarycentric(int triangle_index, double x, double y, std::array<double, 3>& lambda) const {
    const auto& tri = m_triangles.at(triangle_index);
    const auto& A = m_flow_sites[tri.site[0]];
    const auto& B = m_flow_sites[tri.site[1]];
    const auto& C = m_flow_sites[tri.site[2]];

    const double ABx = B.x - A.x, ABy = B.y - A.y;
    const double ACx = C.x - A.x, ACy = C.y - A.y;
    const double det = ABx * ACy - ABy * ACx;

    const double scale = std::max({std::hypot(ABx, ABy), std::hypot(ACx, ACy), std::hypot(C.x - B.x, C.y - B.y)});
    if (std::abs(det) <= 100.0 * std::numeric_limits<double>::epsilon() * scale * scale)
        return false;

    const double APx = x - A.x, APy = y - A.y;
    const double u = (APx * ACy - APy * ACx) / det;
    const double v = (ABx * APy - ABy * APx) / det;

    lambda = {1.0 - u - v, u, v};
    return true;
}

//  
ChWoodCoupling::XYMap ChWoodCoupling::FindXYMap(double x, double y) const {
    XYMap best;
    bool found = false;

    for (int itri = 0; itri < static_cast<int>(m_triangles.size()); ++itri) {
        std::array<double, 3> lambda;
        if (!ComputeBarycentric(itri, x, y, lambda))
            continue;

        const auto& tri = m_triangles[itri];
        const auto& A = m_flow_sites[tri.site[0]];
        const auto& B = m_flow_sites[tri.site[1]];
        const auto& C = m_flow_sites[tri.site[2]];

        // signed distance to edge opposite vertex a = lambda_a * 2*area / edge length
        const double twice_area = std::abs((B.x - A.x) * (C.y - A.y) - (B.y - A.y) * (C.x - A.x));
        const double dist = std::min({lambda[0] * twice_area / std::hypot(C.x - B.x, C.y - B.y),
                                      lambda[1] * twice_area / std::hypot(A.x - C.x, A.y - C.y),
                                      lambda[2] * twice_area / std::hypot(B.x - A.x, B.y - A.y)});

        if (dist >= -m_xy_tolerance && (!found || dist > best.min_signed_distance)) {
            best.site   = tri.site;
            best.lambda = lambda;
            best.min_signed_distance = dist;
            found = true;
        }
    }

    if (!found) {
        std::ostringstream msg;
        msg.precision(17);
        msg << "[ChWoodCoupling] point (" << x << ", " << y << ") is outside the flow cross section (tol "
            << m_xy_tolerance << ")";
        throw std::runtime_error(msg.str());
    }
    return best;
}

ChWoodCoupling::ZMap ChWoodCoupling::FindZMap(double z) const {
    const int nlayers = static_cast<int>(m_z_planes.size());
    const double z0 = m_z_planes.front();
    const double zn = m_z_planes.back();

    // slightly outside the end planes: snap to the end plane
    if (z < z0 - m_z_domain_tolerance || z > zn + m_z_domain_tolerance) {
        std::ostringstream msg;
        msg.precision(17);
        msg << "[ChWoodCoupling] z = " << z << " is outside the flow mesh [" << z0 << ", " << zn << "]";
        throw std::runtime_error(msg.str());
    }
    if (z <= z0)
        return {0, 1, 0.0};
    if (z >= zn)
        return {nlayers - 2, nlayers - 1, 1.0};

    // z0 < z < zn here, so upper is inside the list and never the first plane
    const int upper = static_cast<int>(std::upper_bound(m_z_planes.begin(), m_z_planes.end(), z) - m_z_planes.begin());
    const int lower = upper - 1;
    const double eta = (z - m_z_planes[lower]) / (m_z_planes[upper] - m_z_planes[lower]);

    return {lower, upper, eta};
}

ChWoodCoupling::SpatialMap ChWoodCoupling::FindSpatialMap(double x, double y, double z) const {
    return {FindXYMap(x, y), FindZMap(z)};
}

int ChWoodCoupling::GetFlowNodeFileID(int site, int layer) const {
    return site + layer * m_npts + 1;
}

// The 6 flow nodes of the wedge: 3 sites on the lower plane, then the same 3 on the upper plane
std::array<int, 6> ChWoodCoupling::GetFlowStencilNodeFileIDs(const SpatialMap& map) const {
    std::array<int, 6> ids;
    for (int a = 0; a < 3; ++a) {
        ids[a]     = GetFlowNodeFileID(map.xy.site[a], map.z.lower_layer);
        ids[a + 3] = GetFlowNodeFileID(map.xy.site[a], map.z.upper_layer);
    }
    return ids;
}

const ChWoodCoupling::XYMap& ChWoodCoupling::GetOrCreateCachedXYMap(double x, double y) {
    const std::pair<double, double> key{x, y};
    auto it = m_xy_map_cache.find(key);
    if (it == m_xy_map_cache.end())
        it = m_xy_map_cache.emplace(key, FindXYMap(x, y)).first;
    return it->second;
}

// =============================================================================
// Mechanical maps
// =============================================================================

void ChWoodCoupling::ClearMechanicalMaps() {
    m_mechanical_mesh.reset();
    m_connector_mechanical_maps.clear();
    m_beam_mechanical_maps.clear();
    m_xy_map_cache.clear();
    m_num_mapped_beam_gauss_points = 0;
    m_mechanical_maps_built = false;
}

// Maps are built from the reference positions and kept for the whole run
void ChWoodCoupling::BuildMechanicalMaps(const std::shared_ptr<fea::ChMesh>& mesh) {
    if (m_triangles.empty() || m_z_planes.size() < 2)
        throw std::runtime_error("[ChWoodCoupling] load the flow geometry before building the maps");

    ClearMechanicalMaps();

    for (int iel = 0; iel < static_cast<int>(mesh->GetNumElements()); ++iel) {
        const auto element = mesh->GetElement(iel);

        // CBLCON connector: one point at the section center
        if (auto connector = std::dynamic_pointer_cast<ChElementCBLCON>(element)) {
            const ChVector3d X = connector->GetSection()->Get_center_ref();

            ConnectorMechanicalMap record;
            record.element_index      = iel;
            record.reference_position = {X.x(), X.y(), X.z()};
            record.spatial_map.xy     = GetOrCreateCachedXYMap(X.x(), X.y());
            record.spatial_map.z      = FindZMap(X.z());
            m_connector_mechanical_maps.push_back(record);
        }
        // Curvilinear beam: one point per Gauss point
        else if (auto beam = std::dynamic_pointer_cast<ChElementCurvilinearBeamBezier>(element)) {
            BeamMechanicalMap record;
            record.element_index = iel;

            for (int ig = 0; ig < beam->GetNumGaussPoints(); ++ig) {
                const ChVector3d X = beam->GetGaussPointPosRef(ig);

                SpatialMap map;
                map.xy = GetOrCreateCachedXYMap(X.x(), X.y());
                map.z  = FindZMap(X.z());

                record.reference_positions.push_back({X.x(), X.y(), X.z()});
                record.gauss_maps.push_back(map);
                ++m_num_mapped_beam_gauss_points;
            }
            m_beam_mechanical_maps.push_back(std::move(record));
        }
    }

    if (GetNumMappedMechanicalPoints() == 0)
        throw std::runtime_error("[ChWoodCoupling] mesh has no CBLCON connectors or curvilinear beams");

    m_mechanical_mesh = mesh;
    m_mechanical_maps_built = true;
}

// =============================================================================
// Time stepping
// =============================================================================

void ChWoodCoupling::SetInitialFlowState(const FlowSnapshot& snapshot) {
    CheckSnapshot(snapshot, m_nnodes);
    m_flow_old = snapshot;
}

void ChWoodCoupling::BeginFlowStep(const FlowSnapshot& snapshot, int nsubsteps) {
    if (m_flow_old.empty())
        throw std::runtime_error("[ChWoodCoupling] call SetInitialFlowState first");
    if (nsubsteps <= 0)
        throw std::invalid_argument("[ChWoodCoupling] nsubsteps must be > 0");
    CheckSnapshot(snapshot, m_nnodes);

    m_flow_new         = snapshot;
    m_nsubsteps        = nsubsteps;
    m_current_substep  = 0;
    m_flow_step_active = true;
}

// k = 1..nsubsteps, in order. Calling the same k again does nothing.
// (outside a flow step m_nsubsteps = 0, so any k is rejected)
void ChWoodCoupling::ApplySubstep(int k) {
    if (k < 1 || k > m_nsubsteps || (k != m_current_substep && k != m_current_substep + 1))
        throw std::out_of_range("[ChWoodCoupling] substep " + std::to_string(k) + " after " +
                                std::to_string(m_current_substep) + " of " + std::to_string(m_nsubsteps) +
                                ", substeps go 1..n in order inside BeginFlowStep/CommitFlowStep");
    m_current_substep = k;
}

// Linear in time between the old and new flow states:
//     alpha  = (k-1)/n   start of substep k
//     dalpha = 1/n
void ChWoodCoupling::GetSubstepValue(const SpatialMap& map, FlowState& q, FlowState& dq) const {
    if (!m_flow_step_active || m_current_substep == 0)
        throw std::runtime_error("[ChWoodCoupling] no active substep, call ApplySubstep first");

    const auto ids = GetFlowStencilNodeFileIDs(map);
    const double alpha  = static_cast<double>(m_current_substep - 1) / m_nsubsteps;
    const double dalpha = 1.0 / m_nsubsteps;

    q  = {0.0, 0.0, 0.0};
    dq = {0.0, 0.0, 0.0};

    for (int a = 0; a < 3; ++a) {
        const auto& q0L = m_flow_old[ids[a] - 1];
        const auto& q0U = m_flow_old[ids[a + 3] - 1];
        const auto& q1L = m_flow_new[ids[a] - 1];
        const auto& q1U = m_flow_new[ids[a + 3] - 1];

        const double wL = map.xy.lambda[a] * (1.0 - map.z.eta);
        const double wU = map.xy.lambda[a] * map.z.eta;

        for (int c = 0; c < 2; ++c) {  // c = 0: T, c = 1: RH
            const double dL = q1L[c] - q0L[c];
            const double dU = q1U[c] - q0U[c];

            q[c]  += wL * (q0L[c] + alpha * dL) + wU * (q0U[c] + alpha * dU);
            dq[c] += dalpha * (wL * dL + wU * dU);
        }
    }
}

// Push T, RH, dT, dRH of the current substep to every mapped CBL point
void ChWoodCoupling::SetMechanicalEnvironment() {
    if (!m_mechanical_maps_built)
        throw std::runtime_error("[ChWoodCoupling] call BuildMechanicalMaps first");

    // element  checked when the maps were built
    auto mesh = m_mechanical_mesh.lock();
    FlowState q, dq;

    for (const auto& record : m_connector_mechanical_maps) {
        auto connector = std::static_pointer_cast<ChElementCBLCON>(mesh->GetElement(record.element_index));
        GetSubstepValue(record.spatial_map, q, dq);
        connector->SetLocalEnv(q[0], q[1], dq[0], dq[1]);
    }

    for (const auto& record : m_beam_mechanical_maps) {
        auto beam = std::static_pointer_cast<ChElementCurvilinearBeamBezier>(mesh->GetElement(record.element_index));
        for (int ig = 0; ig < static_cast<int>(record.gauss_maps.size()); ++ig) {
            GetSubstepValue(record.gauss_maps[ig], q, dq);
            beam->SetLocalEnv(ig, q[0], q[1], dq[0], dq[1]);
        }
    }
}

void ChWoodCoupling::CommitFlowStep() {
    if (!m_flow_step_active || m_current_substep != m_nsubsteps)
        throw std::runtime_error("[ChWoodCoupling] commit needs an open flow step with all substeps done (" +
         std::to_string(m_current_substep) + " of " + std::to_string(m_nsubsteps) + ")");

    // new flow state becomes the old one for the next step
    m_flow_old.swap(m_flow_new);
    m_flow_new.clear();

    m_nsubsteps        = 0;
    m_current_substep  = 0;
    m_flow_step_active = false;
}

// =============================================================================
// Tolerances
// =============================================================================

void ChWoodCoupling::SetXYTolerance(double tolerance) {
    if (tolerance != m_xy_tolerance) {
        m_xy_tolerance = tolerance;
        ClearMechanicalMaps();
    }
}

void ChWoodCoupling::SetZDomainTolerance(double tolerance) {
    if (tolerance != m_z_domain_tolerance) {
        m_z_domain_tolerance = tolerance;
        ClearMechanicalMaps();
    }
}

}  // end of namespace wood
}  // end of namespace chrono
