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

#ifndef CHWOOD_COUPLING_H
#define CHWOOD_COUPLING_H

#include <array>
#include <cstddef>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "chrono_wood/ChWoodApi.h"
#include "chrono_wood/ChFlowDataProvider.h"

namespace chrono {

namespace fea {
class ChMesh;
}

namespace wood {

class ChWoodApi ChWoodCoupling {
public:
    // -------------------------------------------------------------------------
    // Map data
    // -------------------------------------------------------------------------

    struct FlowSite2D {
        double x = 0.0;
        double y = 0.0;
    };

    struct FlowTriangle2D {
        std::array<int, 3> site = {{-1, -1, -1}};
    };

    struct XYMap {
        std::array<int, 3>    site   = {{-1, -1, -1}};
        std::array<double, 3> lambda = {{0.0, 0.0, 0.0}};
        double min_signed_distance = 0.0;  // distance to the closest triangle edge, < 0 outside
    };

    struct ZMap {
        int lower_layer = -1;
        int upper_layer = -1;
        double eta      = 0.0;
    };

    struct SpatialMap {
        XYMap xy;
        ZMap  z;
    };

    struct ConnectorMechanicalMap {
        int element_index = -1;
        std::array<double, 3> reference_position = {{0.0, 0.0, 0.0}};
        SpatialMap spatial_map;
    };

    struct BeamMechanicalMap {
        int element_index = -1;
        std::vector<std::array<double, 3>> reference_positions;
        std::vector<SpatialMap> gauss_maps;
    };

    ChWoodCoupling() = default;

    // -------------------------------------------------------------------------
    // Flow geometry
    // -------------------------------------------------------------------------

    void LoadFlowGeometry(const std::string& flow_mesh_file, const std::string& flow_triangle_file);

    int GetNumFlowSites() const { return m_npts; }
    int GetNumFlowTriangles() const { return static_cast<int>(m_triangles.size()); }
    int GetNumFlowLayers() const { return static_cast<int>(m_z_planes.size()); }
    int GetNumFlowNodes() const { return m_nnodes; }

    const FlowSite2D& GetFlowSite(int site) const { return m_flow_sites.at(site); }
    const FlowTriangle2D& GetFlowTriangle(int triangle) const { return m_triangles.at(triangle); }
    double GetFlowZPlane(int layer) const { return m_z_planes.at(layer); }
    const std::vector<double>& GetFlowZPlanes() const { return m_z_planes; }

    XYMap FindXYMap(double x, double y) const;
    ZMap FindZMap(double z) const;
    SpatialMap FindSpatialMap(double x, double y, double z) const;
    std::array<int, 6> GetFlowStencilNodeFileIDs(const SpatialMap& map) const;

    // -------------------------------------------------------------------------
    // Time stepping: one flow step split in nsubsteps mechanical substeps
    // -------------------------------------------------------------------------

    void SetInitialFlowState(const FlowSnapshot& snapshot);
    void BeginFlowStep(const FlowSnapshot& snapshot, int nsubsteps);
    void ApplySubstep(int k);

    // q  : value at the start of the current mechanical substep
    // dq : increment over that substep
    void GetSubstepValue(const SpatialMap& map, FlowState& q, FlowState& dq) const;

    void SetMechanicalEnvironment();
    void CommitFlowStep();

    // Changing a tolerance clears the mechanical maps, call BuildMechanicalMaps() again
    void SetXYTolerance(double tolerance);
    double GetXYTolerance() const { return m_xy_tolerance; }

    void SetZDomainTolerance(double tolerance);
    double GetZDomainTolerance() const { return m_z_domain_tolerance; }

    // -------------------------------------------------------------------------
    // Mechanical maps (CBLCON connectors + curvilinear beam Gauss points)
    // -------------------------------------------------------------------------

    void BuildMechanicalMaps(const std::shared_ptr<fea::ChMesh>& mesh);
    void ClearMechanicalMaps();

    bool HasMechanicalMaps() const { return m_mechanical_maps_built; }

    const std::vector<ConnectorMechanicalMap>& GetConnectorMechanicalMaps() const { return m_connector_mechanical_maps; }
    const std::vector<BeamMechanicalMap>& GetBeamMechanicalMaps() const { return m_beam_mechanical_maps; }

    std::size_t GetNumMappedConnectors() const { return m_connector_mechanical_maps.size(); }
    std::size_t GetNumMappedBeams() const { return m_beam_mechanical_maps.size(); }
    std::size_t GetNumMappedBeamGaussPoints() const { return m_num_mapped_beam_gauss_points; }
    std::size_t GetNumMappedMechanicalPoints() const {
        return m_connector_mechanical_maps.size() + m_num_mapped_beam_gauss_points;
    }

private:
    void LoadTriangleTopology(const std::string& filename);
    void LoadFlowMeshNodes(const std::string& filename);

    bool ComputeBarycentric(int triangle_index, double x, double y, std::array<double, 3>& lambda) const;

    int GetFlowNodeFileID(int site, int layer) const;
    const XYMap& GetOrCreateCachedXYMap(double x, double y);

    // flow geometry
    int m_npts   = 0;  // sites per z-plane
    int m_nnodes = 0;  // m_npts * number of z-planes

    std::vector<FlowSite2D>     m_flow_sites;
    std::vector<FlowTriangle2D> m_triangles;
    std::vector<double>         m_z_planes;

    double m_xy_tolerance       = 1.0e-10;
    double m_z_domain_tolerance = 1.0e-12;

    // flow step
    FlowSnapshot m_flow_old;
    FlowSnapshot m_flow_new;
    int  m_nsubsteps        = 0;
    int  m_current_substep  = 0;
    bool m_flow_step_active = false;

    // mechanical side
    std::weak_ptr<fea::ChMesh> m_mechanical_mesh;
    std::vector<ConnectorMechanicalMap> m_connector_mechanical_maps;
    std::vector<BeamMechanicalMap>      m_beam_mechanical_maps;
    std::map<std::pair<double, double>, XYMap> m_xy_map_cache;  // same xy repeats along z, search it once

    std::size_t m_num_mapped_beam_gauss_points = 0;
    bool m_mechanical_maps_built = false;
};

}  // end of namespace wood
}  // end of namespace chrono

#endif
