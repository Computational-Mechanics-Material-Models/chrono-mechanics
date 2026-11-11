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
// Node-to-triangle frictional interface element (Chrono V10).
//
// A single class serves both node types. An element uses EITHER four
// ChNodeFEAxyz nodes (3 DOF each, 12 element DOFs) OR four ChNodeFEAxyzrot
// nodes (6 DOF each, 24 element DOFs); the two kinds are not mixed in one
// element. The contact acts on translations only; rotational DOFs, when
// present, receive zero force and zero stiffness.
//
// Contact law: compression-only penalty normal spring (no force for an open
// gap), spring-slider Coulomb friction with slip-dependent friction coefficient
// mu(s) = mu_dyn + (mu0 - mu_dyn) s0 / (s0 + s).
// History variables (elastic tangential displacement, slip) are
// committed only in ElementUpdateEndStep(), i.e. at the end of each accepted
// time step, so Newton iterations inside a step do not pollute them.
// =============================================================================
//

#ifndef CH_ELEMENT_FRICTIONAL_INTERFACE_H
#define CH_ELEMENT_FRICTIONAL_INTERFACE_H

#include <array>

#include "chrono_ldpm/ChLdpmApi.h"

#include "chrono/physics/ChSystem.h"
#include "chrono/physics/ChBody.h"
#include "chrono/physics/ChLinkBase.h"

#include "chrono/fea/ChMesh.h"
#include "chrono/fea/ChElementGeneric.h"
#include "chrono/fea/ChNodeFEAxyz.h"
#include "chrono/fea/ChNodeFEAxyzrot.h"
#include "chrono/fea/ChMeshSurface.h"

using namespace chrono;
using namespace fea;

namespace chrono {
namespace ldpm {

/// @addtogroup fea_elements
/// @{

/// Closest point to P on triangle ABC (Voronoi-region search).
/// Also returns the barycentric weights (w1, w2, w3) of the returned point,
/// i.e. closest = w1 A + w2 B + w3 C.
ChLdpmApi ChVector3d ClosestPointOnTriangle(const ChVector3d& P,
                                            const ChVector3d& A,
                                            const ChVector3d& B,
                                            const ChVector3d& C,
                                            double& w1,
                                            double& w2,
                                            double& w3);

/// Closest point to P on triangle ABC.
ChLdpmApi ChVector3d ClosestPointOnTriangle(const ChVector3d& P,
                                            const ChVector3d& A,
                                            const ChVector3d& B,
                                            const ChVector3d& C);

/// Frictional interface between a triangular face (nodes A, B, C) and a node P.
/// All four nodes are ChNodeFEAxyz, or all four are ChNodeFEAxyzrot.
/// The node P is often mass-less; in a dynamic analysis it needs a mass or a
/// constraint.
class ChLdpmApi ChElementFrictionalInterface : public ChElementGeneric, public ChLoadableUVW {
  public:
    ChElementFrictionalInterface();
    ~ChElementFrictionalInterface();

    // ---- nodes / DOF layout -------------------------------------------------

    virtual unsigned int GetNumNodes() override { return 4; }
    virtual unsigned int GetNumCoordsPosLevel() override { return 4 * NdofW(); }
    virtual unsigned int GetNodeNumCoordsPosLevel(unsigned int n) override { return NdofW(); }

    virtual std::shared_ptr<ChNodeFEAbase> GetNode(unsigned int n) override {
        if (use_rot)
            return nodes_rot[n];
        return nodes_xyz[n];
    }

    /// Set the triangle nodes (A, B, C) and the contact node P, all ChNodeFEAxyz.
    virtual void SetNodes(std::shared_ptr<ChNodeFEAxyz> nodeA,
                          std::shared_ptr<ChNodeFEAxyz> nodeB,
                          std::shared_ptr<ChNodeFEAxyz> nodeC,
                          std::shared_ptr<ChNodeFEAxyz> nodeP);

    /// Set the triangle nodes (A, B, C) and the contact node P, all ChNodeFEAxyzrot.
    virtual void SetNodes(std::shared_ptr<ChNodeFEAxyzrot> nodeA,
                          std::shared_ptr<ChNodeFEAxyzrot> nodeB,
                          std::shared_ptr<ChNodeFEAxyzrot> nodeC,
                          std::shared_ptr<ChNodeFEAxyzrot> nodeP);

    /// True if the element uses ChNodeFEAxyzrot nodes (6 DOF per node).
    bool HasRotationalNodes() const { return use_rot; }

    /// Current position of node n.
    ChVector3d GetNodePos(unsigned int n) const;

    /// Current velocity of node n.
    ChVector3d GetNodePosDt(unsigned int n) const;

    // ---- ChLoadable ---------------------------------------------------------

    virtual unsigned int GetLoadableNumCoordsPosLevel() override { return 4 * NdofX(); }
    virtual unsigned int GetLoadableNumCoordsVelLevel() override { return 4 * NdofW(); }

    virtual void LoadableGetStateBlockPosLevel(int block_offset, ChState& mD) override;
    virtual void LoadableGetStateBlockVelLevel(int block_offset, ChStateDelta& mD) override;

    virtual void LoadableStateIncrement(const unsigned int off_x,
                                        ChState& x_new,
                                        const ChState& x,
                                        const unsigned int off_v,
                                        const ChStateDelta& Dv) override;

    virtual unsigned int GetNumFieldCoords() override { return NdofW(); }
    virtual unsigned int GetNumSubBlocks() override { return 4; }
    virtual unsigned int GetSubBlockOffset(unsigned int nblock) override {
        return NodeBase(nblock)->NodeGetOffsetVelLevel();
    }
    virtual unsigned int GetSubBlockSize(unsigned int nblock) override { return NdofW(); }
    virtual bool IsSubBlockActive(unsigned int nblock) const override { return !NodeBase(nblock)->IsFixed(); }

    virtual void LoadableGetVariables(std::vector<ChVariables*>& mvars) override;

    virtual double GetDensity() override { return 0; }

    virtual void ComputeNF(const double U,
                           const double V,
                           const double W,
                           ChVectorDynamic<>& Qi,
                           double& detJ,
                           const ChVectorDynamic<>& F,
                           ChVectorDynamic<>* state_x,
                           ChVectorDynamic<>* state_w) override {}

    // ---- FEA element --------------------------------------------------------

    virtual void Update() override;
    virtual void GetStateBlock(ChVectorDynamic<>& mD) override;

    virtual void ComputeKRMmatricesGlobal(ChMatrixRef H,
                                          double Kfactor,
                                          double Rfactor = 0,
                                          double Mfactor = 0) override;
    virtual void ComputeInternalForces(ChVectorDynamic<>& Fi) override;

    /// Commit the incremental/history state (slip, elastic tangential
    /// displacement) at the end of an accepted step.
    virtual void ElementUpdateEndStep(double time);

    // ---- parameters ---------------------------------------------------------

    /// Normal penalty stiffness per unit area (scaled in SetupInitial(), see SetPenaltyArea()).
    virtual void SetSpringCoefficient(double ms) { spring_k = ms; }
    virtual double GetSpringCoefficient() { return spring_k; }

    /// Tangential penalty stiffness as a fraction of the normal one (default 1).
    /// A stiff tangential spring makes sliding converge very slowly under the
    /// elastic predictor (contraction ~ 1 - K_block/k_t); 0.01-0.1 is typical.
    virtual void SetTangentialStiffnessRatio(double r) { kt_ratio = r; }
    virtual double GetTangentialStiffnessRatio() const { return kt_ratio; }

    /// Node-to-surface use: scale the penalty by this area (the slave node's
    /// tributary area) instead of sqrt(master face area). Set before setup.
    virtual void SetPenaltyArea(double A) { penalty_area = A; }
    virtual double GetPenaltyArea() const { return penalty_area; }

    virtual void SetInitialFrictionCoefficient(double mmu0) { mu0 = mmu0; }
    virtual double GetInitialFrictionCoefficient() { return mu0; }

    virtual void SetDynamicFrictionCoefficient(double mmudyn) { mudyn = mmudyn; }
    virtual double GetDynamicFrictionCoefficient() { return mudyn; }

    virtual void SetS0Coefficient(double ms0) { s0 = ms0; }
    virtual double GetS0Coefficient() { return s0; }

    /// Reverse the face normal.
    virtual void FlipFaceDir(bool mreverse) { reverse = mreverse; }
    virtual bool GetFaceDirFlipped() { return reverse; }

    /// Recompute barycentric weights each iteration as the clamped closest-point
    /// weights (default on). Off = unclamped plane-projection weights, which can
    /// extrapolate the force outside the face once it deforms.
    virtual void SetClampWeights(bool b) { clamp_weights = b; }
    virtual bool GetClampWeights() const { return clamp_weights; }

    /// Use the consistent linearization of the return map while sliding
    /// (unsymmetric) instead of the elastic tangent (all elements, default off).
    static void SetConsistentFrictionTangent(bool b) { consistent_friction = b; }
    static bool GetConsistentFrictionTangent() { return consistent_friction; }

    // ---- results ------------------------------------------------------------

    virtual double GetCurrentFrictionCoefficient(double Dslip) {
        return mudyn + (mu0 - mudyn) * s0 / (s0 + Dslip);
    }

    virtual double GetSlip() { return slip_t; }
    virtual double GetCurrentMu() { return GetCurrentFrictionCoefficient(slip_t); }
    virtual double GetPenetration() { return penetration; }
    virtual ChVector3d GetCurrentForce() { return Force; }

    virtual double GetNormalSpringEnergy() {
        double ov = std::max(0.0, -penetration);
        return 0.5 * spring_k * ov * ov;
    }
    virtual double GetTangentialSpringEnergy() {
        return 0.5 * spring_k * kt_ratio * (uel_t1 * uel_t1 + uel_t2 * uel_t2);
    }
    virtual double GetDissipatedEnergy() { return diss_t; }
    virtual double GetTangentialForceNorm() { return Ft_norm; }

    /// Recompute the contact frame, penetration and barycentric weights from the
    /// CURRENT node positions (called by Update() on every Newton iteration).
    virtual void UpdateContactGeometry();
    virtual bool IsGeometryValid() const { return geometry_valid; }
    virtual unsigned int GetFlippedNormalCount() const { return n_flipped_normal; }

    // ---- builders -----------------------------------------------------------
    // The parameters of 'this' (stiffness, friction, ...) are copied to
    // every created element.

    /// Create an interface between m_node and the first face of m_surface whose
    /// distance to the node is below max_dist. ChLDPMFace faces are used with a
    /// ChNodeFEAxyzrot m_node, ChTetrahedronFace faces with a ChNodeFEAxyz m_node.
    /// Returns true if an element was created.
    virtual bool CreateInteractionNodeToTriFace(ChSystem& sys,
                                                std::shared_ptr<ChMesh>& my_mesh,
                                                std::shared_ptr<ChMeshSurface> m_surface,
                                                std::shared_ptr<ChNodeFEAbase> m_node,
                                                double max_dist = 1e-4,
                                                bool reverse = false);

    /// Build the surface faces from node_list, put a new node at the centroid of
    /// each face, tie it to m_body and connect it to the face with an interface.
    /// ChNodeFEAxyzrot nodes: LDPM surface, ChNodeFEAxyzrot centroid nodes tied
    /// with ChLinkMateGeneric (translations). ChNodeFEAxyz nodes: tetrahedral
    /// surface, ChNodeFEAxyz centroid nodes tied with ChLinkNodeFrame.
    /// Returns the created links (already added to sys), one per element.
    virtual std::vector<std::shared_ptr<ChLinkBase>> CreateInteractionNodeToBody(ChSystem& sys,
                                             std::shared_ptr<ChMesh>& my_mesh,
                                             std::vector<std::shared_ptr<ChNodeFEAbase>> node_list,
                                             std::shared_ptr<ChBody> m_body,
                                             bool reverse = false);

  private:
    virtual void SetupInitial(ChSystem* system) override;

    // Contact state (open / stick / slide) and forces at the current iterate.
    struct ContactEval {
        bool active = false;  // penetration < 0
        bool slide = false;
        double F_normal = 0;
        double F_t1 = 0, F_t2 = 0;
        double tel1 = 0, tel2 = 0;
        double scl = 1.0;
        double mu = 0;
    };
    void EvalContact(ContactEval& ce);

    // Common part of the two SetNodes().
    void InitNodes();
    // Base pointer of node n.
    ChNodeFEAbase* NodeBase(unsigned int n) const {
        if (use_rot)
            return nodes_rot[n].get();
        return nodes_xyz[n].get();
    }
    // DOFs per node: velocity level (3 or 6) and position level (3 or 7).
    unsigned int NdofW() const { return use_rot ? 6 : 3; }
    unsigned int NdofX() const { return use_rot ? 7 : 3; }
    // Store the current node positions as the committed ones (Un_1).
    void CommitNodePositions();
    // Relative displacement increment of P w.r.t. the face point since the
    // last accepted step (current positions minus Un_1).
    ChVector3d RelativeDisplacementIncrement() const;
    // New element with the same parameters as this one.
    std::shared_ptr<ChElementFrictionalInterface> CloneParameters() const;

    // nodes (only one of the two arrays is filled, depending on use_rot)
    std::array<std::shared_ptr<ChNodeFEAxyz>, 4> nodes_xyz;
    std::array<std::shared_ptr<ChNodeFEAxyzrot>, 4> nodes_rot;
    bool use_rot = false;

    ChMatrix33<> contact_plane;
    ChVector3d Force = {0, 0, 0};
    std::array<ChVector3d, 4> Un_1;  // node positions at last accepted step [A B C P]
    double penetration = 0;
    double mu0 = 0.13;
    double mudyn = 0.015;
    double s0 = 1.3;
    double spring_k = 1.0;
    double kt_ratio = 1.0;
    double penalty_area = 0.0;   // <= 0: use sqrt(face area)
    double N1 = 0, N2 = 0, N3 = 0;
    double slip_t = 0;
    double slip_inc = 0;
    double uel_t1 = 0;
    double uel_t2 = 0;
    double uel_t1_iter = 0;
    double uel_t2_iter = 0;
    double Ft_norm = 0;
    double diss_t = 0;
    bool reverse = false;
    bool geometry_valid = true;
    // Reference (initial) outward normal. If the current face normal turns
    // against it (inverted/strongly distorted triangle) it is used instead.
    // Zero until set in SetupInitial().
    ChVector3d n0 = {0, 0, 0};
    unsigned int n_flipped_normal = 0;
    bool clamp_weights = true;
    static inline bool consistent_friction = false;
};

/// Deprecated: the former 6-DOF variant. ChElementFrictionalInterface now
/// accepts ChNodeFEAxyzrot nodes directly.
using ChElementFrictionalInterfaceRot = ChElementFrictionalInterface;

/// @} fea_elements

}  // end namespace ldpm
}  // end namespace chrono

#endif
