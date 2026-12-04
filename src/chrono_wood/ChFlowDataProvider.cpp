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

#include "chrono_wood/ChFlowDataProvider.h"

#include <fstream>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace chrono {
namespace wood {

// Next line that is not empty and not a # comment
static bool NextDataLine(std::ifstream& in, std::string& line) {
    while (std::getline(in, line)) {
        const auto first = line.find_first_not_of(" \t\r");
        if (first != std::string::npos && line[first] != '#')
            return true;
    }
    return false;
}


// =============================================================================
// Live provider
// =============================================================================

ChLiveFlowProvider::ChLiveFlowProvider(int num_nodes, StateGetter getter)
    : m_num_nodes(num_nodes), m_getter(std::move(getter)) {}

FlowSnapshot ChLiveFlowProvider::GetSnapshot() const {
    FlowSnapshot snapshot(m_num_nodes);
    for (int id = 1; id <= m_num_nodes; ++id) {
        FlowState q = m_getter(id);
        q[2] = 0.0;
        snapshot[id - 1] = q;
    }
    return snapshot;
}

// =============================================================================
// File provider
// =============================================================================

ChFileFlowProvider::ChFileFlowProvider(const std::string& filename) {
    LoadHistory(filename);
}

double ChFileFlowProvider::GetTime(int state) const {
    return m_times.at(state);
}

FlowSnapshot ChFileFlowProvider::GetSnapshot(int state) const {
    const std::streamoff offset = m_state_offsets.at(state);

    std::ifstream in(m_filename, std::ios::in | std::ios::binary);
    in.seekg(offset);

    // Rows were already checked in LoadHistory, here we only read them back
    FlowSnapshot snapshot(m_num_nodes);
    std::string line;
    int id;
    for (auto& q : snapshot) {
        if (!NextDataLine(in, line))
            throw std::runtime_error("[ChFileFlowProvider] cannot read state " + std::to_string(state) +
                                         " back from " + m_filename + " (file moved or changed?)");
        std::istringstream(line) >> id >> q[0] >> q[1];
        q[2] = 0.0;
    }
    return snapshot;
}

//// 
void ChFileFlowProvider::LoadHistory(const std::string& filename) {
    std::ifstream in(filename, std::ios::in | std::ios::binary);
    std::string line, tag;

    // Header 
    if (NextDataLine(in, line))
        std::istringstream(line) >> tag;
    if (tag != "CBL_FLOW_HISTORY_V1")
        throw std::runtime_error("[ChFileFlowProvider] cannot open " + filename + " or it is not a CBL_FLOW_HISTORY_V1 file");

    int num_nodes = 0;
    tag.clear();
    if (NextDataLine(in, line))
        std::istringstream(line) >> tag >> num_nodes;
    if (tag != "NODES" || num_nodes <= 0)
        throw std::runtime_error("[ChFileFlowProvider] missing or bad NODES line");

    // TIME blocks
    std::vector<double> times;
    std::vector<std::streamoff> offsets;

    while (NextDataLine(in, line)) {
        std::istringstream row(line);
        double time;
        if (!(row >> tag >> time) || tag != "TIME")
            throw std::runtime_error("[ChFileFlowProvider] expected a TIME line, got: " + line);
        if (!times.empty() && time <= times.back())
            throw std::runtime_error("[ChFileFlowProvider] TIME must increase (t = " + std::to_string(time) + ")");

        const std::streamoff offset = in.tellg();

        // <node_id> <T> <RH>, node_id = 1..N
        for (int id = 1; id <= num_nodes; ++id) {
            int node_id = 0;
            double T, RH;
            if (!NextDataLine(in, line) || !(std::istringstream(line) >> node_id >> T >> RH) || node_id != id)
                throw std::runtime_error("[ChFileFlowProvider] state at t = " + std::to_string(time) +
                                   ": missing or bad row for node " + std::to_string(id));
        }

        times.push_back(time);
        offsets.push_back(offset);
    }

    m_filename      = filename;
    m_num_nodes     = num_nodes;
    m_times         = std::move(times);
    m_state_offsets = std::move(offsets);
}

}  // end of namespace wood
}  // end of namespace chrono
