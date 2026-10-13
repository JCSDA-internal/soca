/*
 * (C) Copyright 2026- UCAR.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "eckit/exception/Exceptions.h"

#include "soca/Geometry/VerticalCoordinate.h"

namespace {

int gFailures = 0;

#define EXPECT(cond)                                                       \
  do {                                                                     \
    if (!(cond)) {                                                         \
      std::fprintf(stderr, "FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond); \
      ++gFailures;                                                         \
    }                                                                      \
  } while (0)

// Roughly the first layers of the 75-layer hycom1_75_800m grid (layer-centre depths, m).
const std::vector<double> kDepths{1.0, 3.0, 5.0, 7.0, 9.0, 11.0};

bool throws(const std::string & units, const std::vector<double> & depths, double offset) {
  try {
    soca::verticalCoordinate(units, depths.size() == 0 ? 6 : depths.size(), depths, offset);
  } catch (const eckit::Exception &) {
    return true;
  }
  return false;
}

// "levels" is the layer index and needs no depths (unchanged behaviour).
void testLevels() {
  const auto c = soca::verticalCoordinate("levels", 4, std::vector<double>(), 10.0);
  EXPECT(c.size() == 4);
  for (size_t k = 0; k < c.size(); ++k) EXPECT(c[k] == static_cast<double>(k + 1));
}

void testMetres() {
  const auto c = soca::verticalCoordinate("m", kDepths.size(), kDepths, 10.0);
  EXPECT(c == kDepths);
}

// ln(depth + offset): equal steps in this coordinate are equal depth ratios.
void testLogDepth() {
  const auto c = soca::verticalCoordinate("log depth", kDepths.size(), kDepths, 10.0);
  EXPECT(c.size() == kDepths.size());
  for (size_t k = 0; k < c.size(); ++k) {
    EXPECT(std::fabs(c[k] - std::log(kDepths[k] + 10.0)) < 1.0e-12);
  }
  for (size_t k = 1; k < c.size(); ++k) EXPECT(c[k] > c[k - 1]);
}

void testErrors() {
  EXPECT(throws("pressure", kDepths, 10.0));                          // unknown units
  EXPECT(throws("m", std::vector<double>(), 10.0));                   // no depths given
  EXPECT(throws("log depth", std::vector<double>(), 10.0));
  {
    bool caught = false;                                              // wrong length
    try {
      soca::verticalCoordinate("m", kDepths.size() + 1, kDepths, 10.0);
    } catch (const eckit::Exception &) {
      caught = true;
    }
    EXPECT(caught);
  }
  EXPECT(throws("m", std::vector<double>{1.0, 3.0, 3.0}, 10.0));      // not increasing
  EXPECT(throws("m", std::vector<double>{-1.0, 3.0, 5.0}, 10.0));     // negative
  EXPECT(throws("log depth", kDepths, 0.0));                          // offset must be > 0
  EXPECT(!throws("m", kDepths, 0.0));                                 // offset unused for "m"
}

}  // namespace

int main() {
  testLevels();
  testMetres();
  testLogDepth();
  testErrors();
  if (gFailures > 0) {
    std::fprintf(stderr, "%d failure(s)\n", gFailures);
    return 1;
  }
  std::printf("TestVerticalCoordinate: all passed\n");
  return 0;
}
