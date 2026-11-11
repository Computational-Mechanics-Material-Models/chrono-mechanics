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
// Authors: Erol Lale
// =============================================================================
// Node-to-triangle frictional interface element (ChNodeFEAxyz or
// ChNodeFEAxyzrot nodes, not mixed in one element).
// =============================================================================
//

#include "chrono_ldpm/ChElementFrictionalInterface.h"
#include "chrono_ldpm/ChLDPMFace.h"
#include "chrono_ldpm/ChMeshSurfaceLDPM.h"

#include "chrono/fea/ChTetrahedronFace.h"
#include "chrono/fea/ChLinkNodeFrame.h"
#include "chrono/physics/ChLinkMate.h"
#include "chrono/utils/ChUtilsGeometry.h"

#include <cmath>
#include <stdexcept>

namespace chrono {
namespace ldpm {

namespace {

inline bool IsFiniteVec(const ChVector3d& v) {
    return std::isfinite(v.x()) && std::isfinite(v.y()) && std::isfinite(v.z());
}

}  // namespace

// -----------------------------------------------------------------------------
// Closest point on a triangle
// -----------------------------------------------------------------------------

// Voronoi-region closest point, also returning the barycentric weights of the
// returned point. Keeping the weights and the closest point consistent matters:
// the penetration is measured to the CLAMPED point, so extrapolated
// plane-projection weights would apply the contact force outside the element.
ChVector3d ClosestPointOnTriangle(const ChVector3d& P,
                                  const ChVector3d& A,
                                  const ChVector3d& B,
                                  const ChVector3d& C,
                                  double& w1,
                                  double& w2,
                                  double& w3) {
    ChVector3d AB = B - A;
    ChVector3d AC = C - A;
    ChVector3d AP = P - A;

    double d1 = AB.Dot(AP);
    double d2 = AC.Dot(AP);
    if (d1 <= 0.0 && d2 <= 0.0) {
        w1 = 1.0; w2 = 0.0; w3 = 0.0;
        return A;
    }

    ChVector3d BP = P - B;
    double d3 = AB.Dot(BP);
    double d4 = AC.Dot(BP);
    if (d3 >= 0.0 && d4 <= d3) {
        w1 = 0.0; w2 = 1.0; w3 = 0.0;
        return B;
    }

    double vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
        double v = d1 / (d1 - d3);
        w1 = 1.0 - v; w2 = v; w3 = 0.0;
        return A + v * AB;
    }

    ChVector3d CP = P - C;
    double d5 = AB.Dot(CP);
    double d6 = AC.Dot(CP);
    if (d6 >= 0.0 && d5 <= d6) {
        w1 = 0.0; w2 = 0.0; w3 = 1.0;
        return C;
    }

    double vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
        double w = d2 / (d2 - d6);
        w1 = 1.0 - w; w2 = 0.0; w3 = w;
        return A + w * AC;
    }

    double va = d3 * d6 - d5 * d4;
    if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
        double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        w1 = 0.0; w2 = 1.0 - w; w3 = w;
        return B + w * (C - B);
    }

    double denom = 1.0 / (va + vb + vc);
    double v = vb * denom;
    double w = vc * denom;
    w1 = 1.0 - v - w;
    w2 = v;
    w3 = w;
    return A + AB * v + AC * w;
}

ChVector3d ClosestPointOnTriangle(const ChVector3d& P, const ChVector3d& A, const ChVector3d& B, const ChVector3d& C) {
    double w1, w2, w3;
    return ClosestPointOnTriangle(P, A, B, C, w1, w2, w3);
}

// -----------------------------------------------------------------------------
// Construction / nodes
// -----------------------------------------------------------------------------

ChElementFrictionalInterface::ChElementFrictionalInterface() {}

ChElementFrictionalInterface::~ChElementFrictionalInterface() {}

void ChElementFrictionalInterface::SetNodes(std::shared_ptr<ChNodeFEAxyz> nodeA,
                                            std::shared_ptr<ChNodeFEAxyz> nodeB,
                                            std::shared_ptr<ChNodeFEAxyz> nodeC,
                                            std::shared_ptr<ChNodeFEAxyz> nodeP) {
    use_rot = false;
    nodes_xyz = {{nodeA, nodeB, nodeC, nodeP}};
    nodes_rot = {};
    InitNodes();
}

void ChElementFrictionalInterface::SetNodes(std::shared_ptr<ChNodeFEAxyzrot> nodeA,
                                            std::shared_ptr<ChNodeFEAxyzrot> nodeB,
                                            std::shared_ptr<ChNodeFEAxyzrot> nodeC,
                                            std::shared_ptr<ChNodeFEAxyzrot> nodeP) {
    use_rot = true;
    nodes_rot = {{nodeA, nodeB, nodeC, nodeP}};
    nodes_xyz = {};
    InitNodes();
}

void ChElementFrictionalInterface::InitNodes() {
    for (int i = 0; i < 4; ++i) {
        if (!NodeBase(i))
            throw std::invalid_argument("ChElementFrictionalInterface::SetNodes: null node");
    }

    std::vector<ChVariables*> mvars;
    LoadableGetVariables(mvars);
    Kmatr.SetVariables(mvars);

    Un_1 = {};
    slip_inc = 0;

    UpdateContactGeometry();
}

ChVector3d ChElementFrictionalInterface::GetNodePos(unsigned int n) const {
    return use_rot ? nodes_rot[n]->GetPos() : nodes_xyz[n]->GetPos();
}

ChVector3d ChElementFrictionalInterface::GetNodePosDt(unsigned int n) const {
    return use_rot ? nodes_rot[n]->GetPosDt() : nodes_xyz[n]->GetPosDt();
}

void ChElementFrictionalInterface::CommitNodePositions() {
    for (unsigned int i = 0; i < 4; ++i)
        Un_1[i] = GetNodePos(i);
}

// -----------------------------------------------------------------------------
// Contact geometry
// -----------------------------------------------------------------------------

// Single source of truth for the contact geometry of this element.
// Called from SetNodes(), SetupInitial() and Update(). Chrono calls Update()
// through StateSolveCorrection() on every Newton iteration, so the geometry
// tracks the current iterate within a step. Degenerate or non-finite geometry is
// rejected here instead of being allowed to propagate NaN into the residual.
void ChElementFrictionalInterface::UpdateContactGeometry() {
    geometry_valid = false;

    const ChVector3d posA = GetNodePos(0);
    const ChVector3d posB = GetNodePos(1);
    const ChVector3d posC = GetNodePos(2);
    const ChVector3d posP = GetNodePos(3);

    ChVector3d e1 = posB - posA;
    ChVector3d e2 = posC - posA;
    ChVector3d e1Xe2 = reverse ? Vcross(e2, e1) : Vcross(e1, e2);

    if (!IsFiniteVec(e1Xe2) || !IsFiniteVec(posA) || !IsFiniteVec(posB) || !IsFiniteVec(posC) ||
        !IsFiniteVec(posP)) {
        return;
    }
    const double area2 = e1Xe2.Length();  // twice the face area
    if (!std::isfinite(area2) || area2 <= 0.0) {
        return;
    }

    ChVector3d n = e1Xe2.GetNormalized();
    ChVector3d t1 = e1.GetNormalized();
    // Inverted / strongly distorted face: the current normal points against the
    // reference one, so the penetration sign would be wrong. Fall back to the
    // reference normal and re-orthogonalize the tangent against it.
    if (n0.Length2() > 0 && Vdot(n, n0) <= 0.0) {
        n = n0;
        t1 = e1 - Vdot(e1, n) * n;
        if (t1.Length() < 1e-12 * e1.Length() || t1.Length() == 0.0)
            t1 = (std::abs(n.x()) < 0.9) ? Vcross(n, VECT_X) : Vcross(n, VECT_Y);
        t1.Normalize();
        n_flipped_normal++;
    }
    ChVector3d t2 = Vcross(n, t1).GetNormalized();
    if (!IsFiniteVec(n) || !IsFiniteVec(t1) || !IsFiniteVec(t2)) {
        return;
    }
    contact_plane.SetFromDirectionAxes(n, t1, t2);

    // Closest point on the triangle plus the barycentric weights used to
    // distribute the contact force to nodes A, B, C.
    ChVector3d PosClosest;
    if (clamp_weights) {
        double w1 = 0.0, w2 = 0.0, w3 = 0.0;
        PosClosest = ClosestPointOnTriangle(posP, posA, posB, posC, w1, w2, w3);
        if (!std::isfinite(w1) || !std::isfinite(w2) || !std::isfinite(w3)) {
            return;
        }
        N1 = w1;
        N2 = w2;
        N3 = w3;
    } else {
        bool is_into = false;
        ChVector3d p_projected;
        (void)utils::PointTriangleDistance(posP, posA, posB, posC, N2, N3, is_into, p_projected);
        if (!std::isfinite(N2) || !std::isfinite(N3)) {
            return;
        }
        N1 = 1.0 - N2 - N3;
        PosClosest = ClosestPointOnTriangle(posP, posA, posB, posC);
    }
    double pen = Vdot(posP - PosClosest, n);
    if (!std::isfinite(pen) || !IsFiniteVec(PosClosest)) {
        return;
    }

    penetration = pen;
    geometry_valid = true;
}

void ChElementFrictionalInterface::SetupInitial(ChSystem* system) {
    UpdateContactGeometry();

    // Scale the penalty once. Default: by sqrt(face area). For node-to-surface
    // use (slave node P on a master face) SetPenaltyArea() gives the slave
    // node's tributary area instead, so k = k_per_area * A_trib does not depend
    // on the master mesh size.
    if (penalty_area > 0.0)
        spring_k *= penalty_area;
    else if (geometry_valid)
        spring_k *= std::sqrt(Vcross(GetNodePos(1) - GetNodePos(0), GetNodePos(2) - GetNodePos(0)).Length());

    if (geometry_valid)
        n0 = contact_plane.GetAxisX();

    // The incremental baseline is the initial configuration, so the first
    // ComputeInternalForces() sees a zero displacement increment.
    CommitNodePositions();
}

void ChElementFrictionalInterface::Update() {
    ChElementGeneric::Update();
    UpdateContactGeometry();
}

// -----------------------------------------------------------------------------
// ChLoadable
// -----------------------------------------------------------------------------

void ChElementFrictionalInterface::LoadableGetStateBlockPosLevel(int block_offset, ChState& mD) {
    for (int i = 0; i < 4; ++i) {
        const int off = block_offset + i * NdofX();
        mD.segment(off, 3) = GetNodePos(i).eigen();
        if (use_rot)
            mD.segment(off + 3, 4) = nodes_rot[i]->GetRot().eigen();
    }
}

void ChElementFrictionalInterface::LoadableGetStateBlockVelLevel(int block_offset, ChStateDelta& mD) {
    for (int i = 0; i < 4; ++i) {
        const int off = block_offset + i * NdofW();
        mD.segment(off, 3) = GetNodePosDt(i).eigen();
        if (use_rot)
            mD.segment(off + 3, 3) = nodes_rot[i]->GetAngVelLocal().eigen();
    }
}

void ChElementFrictionalInterface::LoadableStateIncrement(const unsigned int off_x,
                                                          ChState& x_new,
                                                          const ChState& x,
                                                          const unsigned int off_v,
                                                          const ChStateDelta& Dv) {
    for (unsigned int i = 0; i < 4; ++i)
        NodeBase(i)->NodeIntStateIncrement(off_x + i * NdofX(), x_new, x, off_v + i * NdofW(), Dv);
}

void ChElementFrictionalInterface::LoadableGetVariables(std::vector<ChVariables*>& mvars) {
    for (int i = 0; i < 4; ++i) {
        if (use_rot)
            mvars.push_back(&nodes_rot[i]->Variables());
        else
            mvars.push_back(&nodes_xyz[i]->Variables());
    }
}

void ChElementFrictionalInterface::GetStateBlock(ChVectorDynamic<>& mD) {
    mD.setZero(GetNumCoordsPosLevel());
    for (int i = 0; i < 4; ++i)
        mD.segment(i * NdofW(), 3) = GetNodePos(i).eigen();
}

// -----------------------------------------------------------------------------
// Contact law
// -----------------------------------------------------------------------------

ChVector3d ChElementFrictionalInterface::RelativeDisplacementIncrement() const {
    ChVector3d du[4];
    for (unsigned int i = 0; i < 4; ++i)
        du[i] = GetNodePos(i) - Un_1[i];
    return du[3] - (du[0] * N1 + du[1] * N2 + du[2] * N3);
}

// Contact law at the current iterate (compression-only penalty normal spring +
// spring-slider friction with return mapping). Used by both the residual and
// the tangent, so they always agree on the active set.
void ChElementFrictionalInterface::EvalContact(ContactEval& ce) {
    ce = ContactEval();

    // Un_1 is NOT updated here: it is committed in ElementUpdateEndStep() at the
    // end of the accepted time step, so repeated evaluations during Newton
    // iterations all measure the increment from the same baseline.
    ChVector3d t1 = contact_plane.GetAxisY();
    ChVector3d t2 = contact_plane.GetAxisZ();

    ChVector3d du_rel = RelativeDisplacementIncrement();
    double dut1 = Vdot(du_rel, t1);
    double dut2 = Vdot(du_rel, t2);

    // Open gap: no force (compression only).
    if (penetration >= 0)
        return;

    ce.active = true;
    ce.F_normal = spring_k * penetration;  // < 0
    const double kt_spring = spring_k * kt_ratio;
    ce.mu = GetCurrentFrictionCoefficient(slip_t);
    double ft_max = ce.mu * (-ce.F_normal);

    // Persistent elastic tangential spring (spring-slider): the committed
    // elastic displacement uel_* is not reset every step, so elastic
    // loading/unloading stores and returns energy; sliding dissipates only the
    // plastic slip part.
    ce.tel1 = uel_t1 + dut1;
    ce.tel2 = uel_t2 + dut2;
    double tel = std::sqrt(ce.tel1 * ce.tel1 + ce.tel2 * ce.tel2);

    // ft_max == 0 (mu = 0) is free sliding, not sticking
    if (tel > 0 && kt_spring * tel > ft_max) {
        ce.slide = true;
        ce.scl = ft_max / (kt_spring * tel);
    } else {
        ce.slide = false;
        ce.scl = 1.0;
    }
    ce.F_t1 = kt_spring * ce.tel1 * ce.scl;
    ce.F_t2 = kt_spring * ce.tel2 * ce.scl;
}

void ChElementFrictionalInterface::ComputeKRMmatricesGlobal(ChMatrixRef H,
                                                            double Kfactor,
                                                            double Rfactor,
                                                            double Mfactor) {
    const int nw = (int)GetNumCoordsPosLevel();
    assert((H.rows() == nw) && (H.cols() == nw));
    H.setZero();
    if (!Kfactor)
        return;

    // contact_plane/penetration are refreshed by Update(), which Chrono calls
    // through StateSolveCorrection() on every Newton iteration.
    if (!geometry_valid)
        return;

    // The stiffness is kept also for an open gap (zero residual force): every
    // element starts exactly at pen = 0, and dropping K there leaves Newton blind
    // to the contact closing. The tangential part is the elastic spring also
    // while sliding, unless SetConsistentFrictionTangent(true).
    Eigen::Vector3d n = contact_plane.GetAxisX().eigen();
    Eigen::Vector3d t1 = contact_plane.GetAxisY().eigen();
    Eigen::Vector3d t2 = contact_plane.GetAxisZ().eigen();

    const double kt_spring = spring_k * kt_ratio;
    Eigen::Matrix3d M = spring_k * (n * n.transpose()) + kt_spring * (t1 * t1.transpose() + t2 * t2.transpose());

    // Consistent linearization of the return map while sliding,
    // Ft = ft_max e with ft_max = mu (-k pen) and e = tel/|tel|:
    //   dFt/dut  = ft_max/|tel| (I_t - e e')     (in the tangent plane)
    //   dFt/dpen = -mu k e                        (unsymmetric coupling)
    if (consistent_friction) {
        ContactEval ce;
        EvalContact(ce);
        if (ce.active && ce.slide) {
            double tel = std::sqrt(ce.tel1 * ce.tel1 + ce.tel2 * ce.tel2);
            Eigen::Vector3d e = (ce.tel1 * t1 + ce.tel2 * t2) / tel;
            double ft_max = ce.mu * (-ce.F_normal);
            Eigen::Matrix3d Pt = t1 * t1.transpose() + t2 * t2.transpose();
            M = spring_k * (n * n.transpose()) + (ft_max / tel) * (Pt - e * e.transpose()) -
                ce.mu * spring_k * (e * n.transpose());
        }
    }
    M *= Kfactor;

    // Fi(base i) = N_i Force, Fi(P) = -Force  ->  K = -dFi/du
    // Translational DOFs of node i start at i*NdofW(); rotations get nothing.
    const int nd = (int)NdofW();
    const int oP = 3 * nd;
    const double N[3] = {N1, N2, N3};
    for (int i = 0; i < 3; ++i) {
        const int oi = i * nd;
        for (int j = 0; j < 3; ++j)
            H.block<3, 3>(oi, j * nd) += N[i] * N[j] * M;
        H.block<3, 3>(oi, oP) -= N[i] * M;
        H.block<3, 3>(oP, oi) -= N[i] * M;
    }
    H.block<3, 3>(oP, oP) += M;
}

void ChElementFrictionalInterface::ComputeInternalForces(ChVectorDynamic<>& Fi) {
    const int nw = (int)GetNumCoordsPosLevel();
    assert(Fi.size() == nw);
    Fi.setZero(nw);

    // Geometry is refreshed by Update() on every Newton iteration.
    if (!geometry_valid)
        return;  // degenerate/non-finite element contributes nothing

    ChVector3d n = contact_plane.GetAxisX();
    ChVector3d t1 = contact_plane.GetAxisY();
    ChVector3d t2 = contact_plane.GetAxisZ();

    ContactEval ce;
    EvalContact(ce);

    if (ce.active) {
        uel_t1_iter = ce.tel1 * ce.scl;
        uel_t2_iter = ce.tel2 * ce.scl;
        slip_inc = std::sqrt(ce.tel1 * ce.tel1 + ce.tel2 * ce.tel2) * (1.0 - ce.scl);
        Ft_norm = std::sqrt(ce.F_t1 * ce.F_t1 + ce.F_t2 * ce.F_t2);
        Force = ce.F_normal * n + ce.F_t1 * t1 + ce.F_t2 * t2;
    } else {
        // Contact lost: unload the tangential spring, otherwise it reappears
        // preloaded at zero relative displacement (force jump without work).
        uel_t1_iter = 0.0;
        uel_t2_iter = 0.0;
        slip_inc = 0.0;
        Ft_norm = 0.0;
        Force = {0, 0, 0};
    }

    // translational DOFs only; rotational entries (if any) stay zero
    const int nd = (int)NdofW();
    Fi.segment(0 * nd, 3) = N1 * Force.eigen();
    Fi.segment(1 * nd, 3) = N2 * Force.eigen();
    Fi.segment(2 * nd, 3) = N3 * Force.eigen();
    Fi.segment(3 * nd, 3) = -Force.eigen();
}

// Commit the incremental/history state once the step is accepted.
void ChElementFrictionalInterface::ElementUpdateEndStep(double time) {
    // frictional dissipation of the accepted increment: |Ft| * d(slip) >= 0
    diss_t += Ft_norm * slip_inc;
    slip_t += slip_inc;
    slip_inc = 0;
    uel_t1 = uel_t1_iter;
    uel_t2 = uel_t2_iter;
    CommitNodePositions();
}

// -----------------------------------------------------------------------------
// Builders
// -----------------------------------------------------------------------------

std::shared_ptr<ChElementFrictionalInterface> ChElementFrictionalInterface::CloneParameters() const {
    auto el = chrono_types::make_shared<ChElementFrictionalInterface>();
    el->SetSpringCoefficient(spring_k);
    el->SetTangentialStiffnessRatio(kt_ratio);
    el->SetInitialFrictionCoefficient(mu0);
    el->SetDynamicFrictionCoefficient(mudyn);
    el->SetS0Coefficient(s0);
    el->SetClampWeights(clamp_weights);
    return el;
}

bool ChElementFrictionalInterface::CreateInteractionNodeToTriFace(ChSystem& sys,
                                                                  std::shared_ptr<ChMesh>& my_mesh,
                                                                  std::shared_ptr<ChMeshSurface> m_surface,
                                                                  std::shared_ptr<ChNodeFEAbase> m_node,
                                                                  double max_dist,
                                                                  bool reverse) {
    auto node_rot = std::dynamic_pointer_cast<ChNodeFEAxyzrot>(m_node);
    auto node_xyz = std::dynamic_pointer_cast<ChNodeFEAxyz>(m_node);
    if (!node_rot && !node_xyz)
        throw std::invalid_argument(
            "ChElementFrictionalInterface::CreateInteractionNodeToTriFace: node must be ChNodeFEAxyz or "
            "ChNodeFEAxyzrot");

    const ChVector3d pN = node_rot ? node_rot->GetPos() : node_xyz->GetPos();

    // distance from pN to the triangle (plane distance + out-of-triangle penalty)
    auto tri_distance = [&pN](const ChVector3d& p0, const ChVector3d& p1, const ChVector3d& p2) {
        double u, v;
        bool is_into;
        ChVector3d p_projected;
        double val = std::fabs(utils::PointTriangleDistance(pN, p0, p1, p2, u, v, is_into, p_projected));
        double w = 1 - u - v;
        if (!is_into)
            val += std::max(0.0, -u) + std::max(0.0, -v) + std::max(0.0, -w);
        return val;
    };

    for (const auto& face : m_surface->GetFaces()) {
        std::shared_ptr<ChElementFrictionalInterface> el;
        if (node_rot) {
            auto f = std::dynamic_pointer_cast<ChLDPMFace>(face);
            if (!f)
                continue;
            if (tri_distance(f->GetNode(0)->GetPos(), f->GetNode(1)->GetPos(), f->GetNode(2)->GetPos()) >= max_dist)
                continue;
            el = CloneParameters();
            el->FlipFaceDir(reverse);
            el->SetNodes(f->GetNode(0), f->GetNode(1), f->GetNode(2), node_rot);
        } else {
            auto f = std::dynamic_pointer_cast<ChTetrahedronFace>(face);
            if (!f)
                continue;
            if (tri_distance(f->GetNode(0)->GetPos(), f->GetNode(1)->GetPos(), f->GetNode(2)->GetPos()) >= max_dist)
                continue;
            el = CloneParameters();
            el->FlipFaceDir(reverse);
            el->SetNodes(f->GetNode(0), f->GetNode(1), f->GetNode(2), node_xyz);
        }
        my_mesh->AddElement(el);
        return true;
    }
    return false;
}

std::vector<std::shared_ptr<ChLinkBase>> ChElementFrictionalInterface::CreateInteractionNodeToBody(ChSystem& sys,
                                                               std::shared_ptr<ChMesh>& my_mesh,
                                                               std::vector<std::shared_ptr<ChNodeFEAbase>> node_list,
                                                               std::shared_ptr<ChBody> m_body,
                                                               bool reverse) {
    std::vector<std::shared_ptr<ChLinkBase>> links;
    if (node_list.empty())
        return links;

    const bool rot = (std::dynamic_pointer_cast<ChNodeFEAxyzrot>(node_list.front()) != nullptr);

    if (rot) {
        // LDPM mesh: 6-DOF face nodes, 6-DOF centroid node tied in translation
        auto msurf = chrono_types::make_shared<ChMeshSurfaceLDPM>();
        my_mesh->AddMeshSurface(msurf);
        msurf->AddFacesFromNodeSet(node_list);

        for (const auto& face : msurf->GetFaces()) {
            auto f = std::dynamic_pointer_cast<ChLDPMFace>(face);
            if (!f)
                continue;
            ChVector3d P = (f->GetNode(0)->GetPos() + f->GetNode(1)->GetPos() + f->GetNode(2)->GetPos()) / 3.0;
            auto nodeP = chrono_types::make_shared<ChNodeFEAxyzrot>(ChFrame<>(P, QUNIT));
            nodeP->SetMass(0);
            my_mesh->AddNode(nodeP);

            auto constraintP = chrono_types::make_shared<ChLinkMateGeneric>(true, true, true, false, false, false);
            constraintP->Initialize(nodeP, m_body, false, nodeP->Frame(), nodeP->Frame());
            sys.Add(constraintP);

            auto el = CloneParameters();
            el->FlipFaceDir(reverse);
            el->SetNodes(f->GetNode(0), f->GetNode(1), f->GetNode(2), nodeP);
            my_mesh->AddElement(el);
            links.push_back(constraintP);
        }
    } else {
        // tetrahedral mesh: 3-DOF face nodes, 3-DOF centroid node
        auto msurf = chrono_types::make_shared<ChMeshSurface>();
        my_mesh->AddMeshSurface(msurf);
        msurf->AddFacesFromNodeSet(node_list);

        for (const auto& face : msurf->GetFaces()) {
            auto f = std::dynamic_pointer_cast<ChTetrahedronFace>(face);
            if (!f)
                continue;
            ChVector3d P = (f->GetNode(0)->GetPos() + f->GetNode(1)->GetPos() + f->GetNode(2)->GetPos()) / 3.0;
            auto nodeP = chrono_types::make_shared<ChNodeFEAxyz>(P);
            my_mesh->AddNode(nodeP);

            auto constraintP = chrono_types::make_shared<ChLinkNodeFrame>();
            constraintP->Initialize(nodeP, m_body);
            sys.Add(constraintP);

            auto el = CloneParameters();
            el->FlipFaceDir(reverse);
            el->SetNodes(f->GetNode(0), f->GetNode(1), f->GetNode(2), nodeP);
            my_mesh->AddElement(el);
            links.push_back(constraintP);
        }
    }
    return links;
}

}  // end namespace ldpm
}  // end namespace chrono
