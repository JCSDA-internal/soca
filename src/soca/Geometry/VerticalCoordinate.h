/*
 * (C) Copyright 2026- UCAR.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#ifndef SOCA_GEOMETRY_VERTICALCOORDINATE_H_
#define SOCA_GEOMETRY_VERTICALCOORDINATE_H_

#include <string>
#include <vector>

namespace soca {

/// Vertical coordinate returned by Geometry::verticalCoord, used by oops for vertical
/// localization (e.g. the GETKF "lengthscale units"). One value per layer, top down:
///   "levels"     1, 2, ..., nlevs (the layer index)
///   "m"          nominal layer-centre depths (m), the geometry's "nominal layer depths"
///   "log depth"  ln(depth + offset) with depth as for "m" and offset the geometry's
///                "log depth offset" (m). A lengthscale in these units is a depth ratio,
///                so the localization reaches further at depth, where layers are thick.
std::vector<double> verticalCoordinate(const std::string & units, const size_t nlevs,
                                       const std::vector<double> & nominalDepths,
                                       const double logDepthOffset);

}  // namespace soca

#endif  // SOCA_GEOMETRY_VERTICALCOORDINATE_H_
