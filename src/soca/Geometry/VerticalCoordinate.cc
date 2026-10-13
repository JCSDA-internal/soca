/*
 * (C) Copyright 2026- UCAR.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include <cmath>
#include <numeric>
#include <string>
#include <vector>

#include "eckit/exception/Exceptions.h"

#include "soca/Geometry/VerticalCoordinate.h"

namespace soca {

// -----------------------------------------------------------------------------
std::vector<double> verticalCoordinate(const std::string & units, const size_t nlevs,
                                       const std::vector<double> & nominalDepths,
                                       const double logDepthOffset) {
  if (units == "levels") {
    std::vector<double> coords(nlevs);
    std::iota(coords.begin(), coords.end(), 1.0);
    return coords;
  }

  if (units != "m" && units != "log depth") {
    throw eckit::NotImplemented("Vertical coordinate '" + units + "' not supported. "
      "Supported: 'levels', 'm', 'log depth'.", Here());
  }

  // "m" and "log depth" need one nominal depth per layer, increasing downward.
  if (nominalDepths.size() != nlevs) {
    throw eckit::UserError("Vertical coordinate '" + units + "' needs 'nominal layer depths' "
      "in the geometry with one value per layer (" + std::to_string(nlevs) + "), got "
      + std::to_string(nominalDepths.size()), Here());
  }
  for (size_t k = 0; k < nlevs; ++k) {
    if (nominalDepths[k] < 0.0 || (k > 0 && nominalDepths[k] <= nominalDepths[k - 1])) {
      throw eckit::UserError("'nominal layer depths' must be non-negative and increasing",
                             Here());
    }
  }
  if (units == "m") return nominalDepths;

  if (logDepthOffset <= 0.0) {
    throw eckit::UserError("'log depth offset' must be positive", Here());
  }
  std::vector<double> coords(nlevs);
  for (size_t k = 0; k < nlevs; ++k) coords[k] = std::log(nominalDepths[k] + logDepthOffset);
  return coords;
}

// -----------------------------------------------------------------------------

}  // namespace soca
