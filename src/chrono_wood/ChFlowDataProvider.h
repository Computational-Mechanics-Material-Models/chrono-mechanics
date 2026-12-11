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
// Flow (FLM) data providers for the one-way flow -> CBL coupling
// =============================================================================

#ifndef CHFLOW_DATA_PROVIDER_H
#define CHFLOW_DATA_PROVIDER_H

#include <array>
#include <functional>
#include <ios>
#include <string>
#include <vector>

#include "chrono_wood/ChWoodApi.h"

namespace chrono {
namespace wood {

// FlowState(0): temperature
// FlowState(1): relative humidity
// FlowState(2): not used for now
using FlowState    = std::array<double, 3>;
using FlowSnapshot = std::vector<FlowState>;

// Takes the nodal T/RH directly from a running flow job
class ChWoodApi ChLiveFlowProvider {
public:
    using StateGetter = std::function<FlowState(int)>;

    ChLiveFlowProvider(int num_nodes, StateGetter getter);
    FlowSnapshot GetSnapshot() const;

private:
    int m_num_nodes = 0;
    StateGetter m_getter;
};

// Reads the nodal T/RH history written by the flow run.
// File layout:
//     CBL_FLOW_HISTORY_V1
//     NODES <N>
//     TIME <t>
//     <node_id> <temperature> <RH>     (N rows, node_id = 1..N)
//     TIME <t>
//     ...
class ChWoodApi ChFileFlowProvider {
public:
    ChFileFlowProvider() = default;
    explicit ChFileFlowProvider(const std::string& filename);

    void LoadHistory(const std::string& filename);

    int GetNumStates() const { return static_cast<int>(m_times.size()); }
    int GetNumNodes() const { return m_num_nodes; }
    double GetTime(int state) const;
    FlowSnapshot GetSnapshot(int state) const;

private:
    std::string m_filename;
    int m_num_nodes = 0;
    std::vector<double> m_times;
    std::vector<std::streamoff> m_state_offsets;  // file position of the first node row of each state
};

}  // end of namespace wood
}  // end of namespace chrono

#endif
