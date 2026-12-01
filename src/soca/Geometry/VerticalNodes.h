/*
 * (C) Copyright 2026- UCAR.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <vector>

namespace soca {

/// Levels of the vertical nodes of a column: the top level, then the level nearest to each
/// node depth among levels 0..lastWet, without duplicates.
std::vector<size_t> nodeLevels(const std::vector<double> & depth, const size_t lastWet,
                               const std::vector<double> & nodeDepths);

/// Hat function of node g: levels k1..k2 and weights tau[k - k1], linear in coord between nodes.
/// The deepest node takes all levels down to lastWet with weight 1. Weights sum to 1 at every
/// level 0..lastWet.
void nodeHatSupport(const std::vector<double> & coord, const std::vector<size_t> & nodes,
                    const size_t lastWet, const size_t g, size_t & k1, size_t & k2,
                    std::vector<double> & tau);

}  // namespace soca
