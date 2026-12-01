/*
 * (C) Copyright 2026- UCAR.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include <cmath>
#include <vector>

#include "eckit/testing/Test.h"

#include "soca/Geometry/VerticalNodes.h"

namespace {

// layer-centre depths (m) of a column with layer thicknesses 2, 4, 0.001, 6, 8, 0.001, 0.001:
// a vanished layer mid-column and two at the bottom, so the last wet level is 4
const std::vector<double> kDepth{1.0, 4.0, 6.0005, 9.001, 16.001, 20.0015, 20.0025};
const size_t kLastWet = 4;

// -----------------------------------------------------------------------------

CASE("node levels") {
  // top level always first; nearest wet level; duplicates and nodes below the floor merged
  EXPECT(soca::nodeLevels(kDepth, kLastWet, {}) == (std::vector<size_t>{0}));
  EXPECT(soca::nodeLevels(kDepth, kLastWet, {0.0, 5.0, 9.0}) == (std::vector<size_t>{0, 1, 3}));
  EXPECT(soca::nodeLevels(kDepth, kLastWet, {4.0, 4.5, 100.0}) == (std::vector<size_t>{0, 1, 4}));
}

// -----------------------------------------------------------------------------

CASE("node hat functions") {
  std::vector<double> coord(kDepth.size());
  for (size_t k = 0; k < kDepth.size(); ++k) coord[k] = std::log(kDepth[k] + 10.0);
  const std::vector<size_t> nodes{0, 3};
  size_t k1, k2;
  std::vector<double> tau;

  // weight 1 at the node, sum 1 at every wet level, deepest node takes all levels to lastWet
  std::vector<double> sum(coord.size(), 0.0);
  for (size_t g = 0; g < nodes.size(); ++g) {
    soca::nodeHatSupport(coord, nodes, kLastWet, g, k1, k2, tau);
    EXPECT(tau.size() == k2 - k1 + 1);
    EXPECT(tau[nodes[g] - k1] == 1.0);
    for (size_t k = k1; k <= k2; ++k) {
      EXPECT(tau[k - k1] > 0.0 && tau[k - k1] <= 1.0);
      sum[k] += tau[k - k1];
    }
  }
  EXPECT(k2 == kLastWet);
  for (size_t k = 0; k <= kLastWet; ++k) EXPECT(std::fabs(sum[k] - 1.0) < 1e-14);
  for (size_t k = kLastWet + 1; k < sum.size(); ++k) EXPECT(sum[k] == 0.0);

  // linear in the coordinate: level 1 between nodes 0 and 3
  soca::nodeHatSupport(coord, nodes, kLastWet, 0, k1, k2, tau);
  EXPECT(k1 == 0 && k2 == 2);
  EXPECT(std::fabs(tau[1] - (coord[3] - coord[1]) / (coord[3] - coord[0])) < 1e-14);

  // every level a node
  const std::vector<size_t> all{0, 1, 2, 3, 4};
  for (size_t g = 0; g < all.size(); ++g) {
    soca::nodeHatSupport(coord, all, kLastWet, g, k1, k2, tau);
    EXPECT(k1 == g && k2 == g && tau.size() == 1 && tau[0] == 1.0);
  }
}

// -----------------------------------------------------------------------------

}  // anonymous namespace

int main(int argc, char **argv) {
  return eckit::testing::run_tests(argc, argv);
}
