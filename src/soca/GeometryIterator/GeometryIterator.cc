/*
 * (C) Copyright 2019-2024 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "soca/Geometry/Geometry.h"
#include "soca/GeometryIterator/GeometryIterator.h"

#include "eckit/geometry/Point3.h"
#include "oops/util/Logger.h"

// -----------------------------------------------------------------------------

namespace soca {

// -----------------------------------------------------------------------------

GeometryIterator::GeometryIterator(const GeometryIterator& iter)
  : geom_(iter.geom_), iIndex_(iter.iIndex_), kIndex_(iter.kIndex_),
    klev_(geom_.fields()["vert_coord"].shape(1)) {
}

// -----------------------------------------------------------------------------

GeometryIterator::GeometryIterator(const Geometry& geom,
                                   const size_t & iindex, const size_t & kindex)
  : geom_(geom), iIndex_(iindex), kIndex_(kindex),
    klev_(geom.fields()["vert_coord"].shape(1)) {
}

// -----------------------------------------------------------------------------

bool GeometryIterator::operator==(const GeometryIterator & other) const {
  return (iIndex_ == other.iIndex_ && kIndex_ == other.kIndex_);
}

// -----------------------------------------------------------------------------

bool GeometryIterator::operator!=(const GeometryIterator & other) const {
  return !(*this == other );
}

// -----------------------------------------------------------------------------

eckit::geometry::Point3 GeometryIterator::operator*() const {
  ASSERT(iIndex_ < geom_.functionSpace().size());
  ASSERT(kIndex_ < klev_);
  const auto & lonlat = geom_.functionSpace().lonlat();
  const auto & vLonLat = atlas::array::make_view<double, 2>(lonlat);
  const auto & vertcoord = atlas::array::make_view<double, 2>(geom_.fields()["vert_coord"]);
  return eckit::geometry::Point3(vLonLat(iIndex_, 0), vLonLat(iIndex_, 1),
                                 vertcoord(iIndex_, kIndex_));
}

// -----------------------------------------------------------------------------

/// Get any of the atlas fields, at the current point, stored in the geom FieldSet
double GeometryIterator::getFieldValue(const std::string &fieldName) const {
  const auto & view = atlas::array::make_view<double, 2>(geom_.fields().field(fieldName));
  return view(iIndex_, 0);
}

// -----------------------------------------------------------------------------

GeometryIterator& GeometryIterator::operator++() {
  const auto & fs = geom_.functionSpace();
  if (iIndex_ >= fs.size()) {
    throw eckit::Exception("Can't go past end on geometry iterator");
  }
  const auto & ghost = atlas::array::make_view<int, 1>(fs.ghost());
  // with "iterator skip dry points" in the geometry, step past the points its mask leaves out
  const bool masked = geom_.fields().has("iterator_mask");
  do {
    // if needed, iterate over the vertical index
    if (geom_.IteratorDimension() == 3 && kIndex_ < klev_ - 1) {
      kIndex_++;
    } else {
      kIndex_ = 0;
      do { iIndex_++; } while (iIndex_ < fs.size() && ghost(iIndex_));
    }
  } while (masked && iIndex_ < fs.size() &&
           atlas::array::make_view<int, 2>(geom_.fields()["iterator_mask"])(iIndex_, kIndex_) == 0);
  ASSERT(iIndex_ <= fs.size());
  return *this;
}

// -----------------------------------------------------------------------------

void GeometryIterator::print(std::ostream & os) const {
  const auto & p3 = **this;
  os << "GeometryIterator, lat/lon/depth: " << p3[0] << " / " << p3[1]
     << " / " << p3[2] << std::endl;
}

// -----------------------------------------------------------------------------

}  // namespace soca
