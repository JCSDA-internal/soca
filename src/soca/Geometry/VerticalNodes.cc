/*
 * (C) Copyright 2026- UCAR.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include <cmath>
#include <vector>

#include "eckit/exception/Exceptions.h"

#include "soca/Geometry/VerticalNodes.h"

namespace soca {

// -----------------------------------------------------------------------------
std::vector<size_t> nodeLevels(const std::vector<double> & depth, const size_t lastWet,
                               const std::vector<double> & nodeDepths) {
  std::vector<size_t> nodes{0};
  for (const double d : nodeDepths) {
    size_t kmin = 0;
    for (size_t k = 1; k <= lastWet; ++k) {
      if (std::fabs(depth[k] - d) < std::fabs(depth[kmin] - d)) kmin = k;
    }
    if (kmin > nodes.back()) nodes.push_back(kmin);
  }
  return nodes;
}

// -----------------------------------------------------------------------------
void nodeHatSupport(const std::vector<double> & coord, const std::vector<size_t> & nodes,
                    const size_t lastWet, const size_t g, size_t & k1, size_t & k2,
                    std::vector<double> & tau) {
  ASSERT(g < nodes.size() && nodes[0] == 0 && nodes.back() <= lastWet);
  const size_t kg = nodes[g];
  k1 = (g == 0) ? 0 : nodes[g - 1] + 1;
  k2 = (g + 1 == nodes.size()) ? lastWet : nodes[g + 1] - 1;
  // linear between the node levels ka < kb: in coord, or in level index if coord does not increase
  auto ramp = [&](const size_t k, const size_t ka, const size_t kb) {
    const double den = coord[kb] - coord[ka];
    return den > 0.0 ? (coord[k] - coord[ka]) / den
                     : static_cast<double>(k - ka) / static_cast<double>(kb - ka);
  };
  tau.resize(k2 - k1 + 1);
  for (size_t k = k1; k <= k2; ++k) {
    double w = 1.0;
    if (k < kg) {
      w = ramp(k, nodes[g - 1], kg);
    } else if (k > kg && g + 1 < nodes.size()) {
      w = 1.0 - ramp(k, kg, nodes[g + 1]);
    }
    tau[k - k1] = w;
  }
}

// -----------------------------------------------------------------------------
}  // namespace soca
