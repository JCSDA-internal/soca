/*
 * (C) Copyright 2017-2024 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include <iomanip>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

#include "atlas/field.h"

#include "eckit/geometry/Point3.h"

#include "soca/Geometry/Geometry.h"
#include "soca/GeometryIterator/GeometryIterator.h"
#include "soca/Increment/Increment.h"
#include "soca/Increment/IncrementFortran.h"
#include "soca/State/State.h"

#include "eckit/exception/Exceptions.h"

#include "oops/base/GeometryData.h"
#include "oops/base/LocalIncrement.h"
#include "oops/base/Variables.h"
#include "oops/generic/GlobalInterpolator.h"
#include "oops/util/DateTime.h"
#include "oops/util/Duration.h"
#include "oops/util/Logger.h"
#include "oops/util/FieldSetOperations.h"
#include "oops/util/FieldSetHelpers.h"

#include "ufo/GeoVaLs.h"

using oops::Log;

namespace soca {

  // -----------------------------------------------------------------------------
  /// Constructor, destructor
  // -----------------------------------------------------------------------------
  Increment::Increment(const Geometry & geom, const oops::Variables & vars,
                       const util::DateTime & vt)
    : Fields(geom, vars, vt), nlevs_(geom.fields()["vert_coord"].shape(1))
  {
    // For now, creation of the fields and their accompanying metadata is done on
    // the Fortran side. This will be moved to the C++ side at a later date.
    soca_increment_create_f90(keyFlds_, geom_.toFortran(), vars_, fieldSet_.get());
    zero();
    Log::trace() << "Increment constructed." << std::endl;
  }

  // -----------------------------------------------------------------------------
  // Resolution change
  Increment::Increment(const Geometry & geom, const Increment & other, const bool ad)
    : Increment(geom, other.vars_, other.time_)
  {
    Log::trace() << "Increment resolution change." << std::endl;

    // same geometry, just copy and quit
    if (geom == other.geom_) {
      *this = other;
      return;
    }

    // otherwise, different geometry, do resolution change
    eckit::LocalConfiguration conf;
    conf.set("local interpolator type", "oops unstructured grid interpolator");
    if (ad) {
      // adjoint interpolation
      const oops::GeometryData sourceGeom(geom_.functionSpace(), geom_.fields(),
                                          geom_.levelsAreTopDown(), geom_.getComm());
      oops::GlobalInterpolator interp(conf, sourceGeom,
                                      other.geom_.functionSpace(), geom.getComm());
      interp.applyAD(fieldSet_, other.fieldSet_);
    } else {
      // interpolation
      const oops::GeometryData sourceGeom(other.geom_.functionSpace(), other.geom_.fields(),
                                          other.geom_.levelsAreTopDown(), other.geom_.getComm());
      oops::GlobalInterpolator interp(conf, sourceGeom, geom_.functionSpace(), geom.getComm());
      interp.apply(other.fieldSet_, fieldSet_);
    }

    // TODO(Travis) There is a possibility of missing values if the land masks
    // do not match, handle this somehow?

    // TODO(travis) handle a change of resolution in the vertical, someday

    Log::trace() << "soca::Increment resolution change DONE." << std::endl;
  }

  // -----------------------------------------------------------------------------

  Increment::Increment(const oops::Variables & vars, const Increment & other)
    : Increment(other.geom_, vars, other.time_)
  {
    // assume that the new variables are a subset of the old variables
    for (auto field : fieldSet_) {
      const auto & oth = other.fieldSet().field(field.name());
      const auto & othView = atlas::array::make_view<double, 2>(oth);
      auto view = atlas::array::make_view<double, 2>(field);
      for (int jnode = 0; jnode < field.shape(0); ++jnode) {
        for (int jlevel = 0; jlevel < field.shape(1); ++jlevel) {
          view(jnode, jlevel) = othView(jnode, jlevel);
        }
      }

      field.set_dirty(oth.dirty());
    }
    Log::trace() << "Increment subset copy-created." << std::endl;
  }

  // -----------------------------------------------------------------------------

  Increment::Increment(const Increment & other, const bool copy)
    : Increment(other.geom_, other.vars_, other.time_)
  {
    if (copy) {
      *this = other;
    }
    Log::trace() << "Increment copy-created." << std::endl;
  }

  // -----------------------------------------------------------------------------

  Increment::Increment(const Increment & other)
    : Increment(other.geom_, other.vars_, other.time_)
  {
    *this = other;
    Log::trace() << "Increment copy-created." << std::endl;
  }

  // -----------------------------------------------------------------------------

  Increment::~Increment() {
    soca_increment_delete_f90(toFortran());
    Log::trace() << "Increment destructed" << std::endl;
  }

  // -----------------------------------------------------------------------------
  /// Basic operators
  // -----------------------------------------------------------------------------
  void Increment::diff(const State & x1, const State & x2) {
    ASSERT(this->validTime() == x1.validTime());
    ASSERT(this->validTime() == x2.validTime());
    ASSERT(x1.geometry() == x2.geometry());

    // interpolate state to increment resolution, only if needed
    std::shared_ptr<const State> x1_interp, x2_interp;
    if (geom_ != x1.geometry()) {
      x1_interp = std::make_shared<const State>(geom_, x1);
      x2_interp = std::make_shared<const State>(geom_, x2);
    } else {
      x1_interp.reset(&x1, [](const State *) {});  // don't delete the originals!
      x2_interp.reset(&x2, [](const State *) {});
    }

    // subtract fields
    for (auto & field : fieldSet_) {
      const auto & f1 = x1_interp->fieldSet().field(field.name());
      const auto & f2 = x2_interp->fieldSet().field(field.name());
      const auto & vx1 = atlas::array::make_view<double, 2>(f1);
      const auto & vx2 = atlas::array::make_view<double, 2>(f2);
      auto view = atlas::array::make_view<double, 2>(field);
      for (int jnode = 0; jnode < field.shape(0); ++jnode) {
        for (int jlevel = 0; jlevel < field.shape(1); ++jlevel) {
          view(jnode, jlevel) = vx1(jnode, jlevel) - vx2(jnode, jlevel);
        }
      }
      field.set_dirty(f1.dirty() || f2.dirty());
    }
  }

  // -----------------------------------------------------------------------------

  Increment & Increment::operator=(const Increment & rhs) {
    ASSERT(geom_ == rhs.geom_);
    ASSERT(vars_ == rhs.vars_);

    time_ = rhs.time_;
    util::copyFieldSet(rhs.fieldSet_, fieldSet_);

    return *this;
  }

  // -----------------------------------------------------------------------------

  Increment & Increment::operator+=(const Increment & dx) {
    ASSERT(this->validTime() == dx.validTime());
    ASSERT(geom_ == dx.geom_);

    // note, can't use util::addFieldSets because it doesn't handle a variable
    // being in dx but not being in this
    for (const auto & addField : dx.fieldSet_) {
      if (!fieldSet_.has(addField.name())) continue;

      atlas::Field field = fieldSet_.field(addField.name());

      auto view = atlas::array::make_view<double, 2>(field);
      const auto addView = atlas::array::make_view<double, 2>(addField);
      for (int jnode = 0; jnode < field.shape(0); ++jnode) {
        for (int jlevel = 0; jlevel < field.shape(1); ++jlevel) {
          view(jnode, jlevel) += addView(jnode, jlevel);
        }
      }

      // If either term in the sum is out-of-date, then the result will be out-of-date
      field.set_dirty(field.dirty() || addField.dirty());
    }
    return *this;
  }

  // -----------------------------------------------------------------------------

  Increment & Increment::operator-=(const Increment & dx) {
    ASSERT(this->validTime() == dx.validTime());
    ASSERT(geom_ == dx.geom_);

    util::subtractFieldSets(fieldSet_, dx.fieldSet_);
    return *this;
  }

  // -----------------------------------------------------------------------------

  Increment & Increment::operator*=(const double & zz) {
    util::multiplyFieldSet(fieldSet_, zz);
    return *this;
  }

  // -----------------------------------------------------------------------------

  void Increment::ones() {
    for (auto & field : fieldSet_) {
      auto view = atlas::array::make_view<double, 2>(field);
      view.assign(1.0);
      fieldSet_.set_dirty(false);
    }
  }

  // -----------------------------------------------------------------------------

  void Increment::dirac(const eckit::Configuration & config) {
    soca_increment_dirac_f90(toFortran(), &config);
    Log::trace() << "Increment dirac initialized" << std::endl;
  }

  // -----------------------------------------------------------------------------
  void Increment::zero(const util::DateTime & vt) {
    zero();
    time_ = vt;
  }

  // -----------------------------------------------------------------------------

  void Increment::zero(const oops::Variables & vars) {
    ASSERT(vars <= vars_);
    for (auto & field : fieldSet_) {
      // Set data to zero if needed
      if (vars.has(field.name())) {
        auto view = atlas::array::make_view<double, 2>(field);
        view.assign(0.0);
      }
    }
  }

  // -----------------------------------------------------------------------------
  void Increment::sqrt() {
    util::sqrtFieldSet(fieldSet_);
  }

  // -----------------------------------------------------------------------------

  void Increment::axpy(const double & zz, const Increment & dx, const bool check) {
    ASSERT(!check || validTime() == dx.validTime());
    accumul(zz, dx);
  }

  // -----------------------------------------------------------------------------

  void Increment::schur_product_with(const Increment & dx) {
    util::multiplyFieldSets(fieldSet_, dx.fieldSet_);
  }

  // -----------------------------------------------------------------------------

  void Increment::schur_quotient_with(const Increment & dx) {
    util::divideFieldSets(fieldSet_, dx.fieldSet_);
  }

  // -----------------------------------------------------------------------------

  double Increment::dot_product_with(const Increment & other) const {
    ASSERT(geom_ == other.geom_);

    return util::dotProductFieldSets(fieldSet_, other.fieldSet_,
      fieldSet_.field_names(), geom_.getComm());
  }

  // -----------------------------------------------------------------------------

  void Increment::random() {
    // TODO(travis) use the built-in random. I didn't want to do it with
    // this PR because it would have changed answers.
    soca_increment_random_f90(toFortran());
  }

  // -----------------------------------------------------------------------------

  /// Levels [l1, l2) of a variable with nl levels at the iterator's point (k, covering levels
  /// k1..k2): ocean-level variables take k1..k2, the others (ssh, ice, ...) are whole at k = 0.
  static void localRange(const size_t nl, const size_t nlevs, const size_t k, const size_t k1,
                         const size_t k2, size_t & l1, size_t & l2) {
    l1 = 0;
    l2 = 0;
    if (nl == nlevs) {
      l1 = k1;
      l2 = k2 + 1;
    } else if (k == 0) {
      l2 = nl;
    }
  }

  // -----------------------------------------------------------------------------

  oops::LocalIncrement Increment::getLocal(const GeometryIterator & iter) const {
    size_t k1, k2, l1, l2;
    std::vector<double> tau;
    geom_.localLevels(iter.i(), iter.k(), k1, k2, tau);
    std::vector<double> values;
    std::vector<int> varlens;
    for (const auto & var : vars_.variables()) {
      const auto view = atlas::array::make_view<double, 2>(fieldSet_.field(var));
      localRange(view.shape(1), nlevs_, iter.k(), k1, k2, l1, l2);
      for (size_t l = l1; l < l2; ++l) values.push_back(view(iter.i(), l));
      // 2d: nlevs values per variable, zero-padded (GETKF vertical localization expects that)
      const size_t len = geom_.columnIterator() ? nlevs_ : l2 - l1;
      values.resize(values.size() + len - (l2 - l1), 0.0);
      varlens.push_back(len);
    }
    return oops::LocalIncrement(vars_, values, varlens);
  }

  // -----------------------------------------------------------------------------
  /// Between two vertical nodes a level gets tau-weighted values from both. The upper node's
  /// share is held in pending_ until the lower node is set, so that every level is written once
  /// and after it is read (the analysis may be updated in place of the background).
  void Increment::setLocal(const oops::LocalIncrement & values, const GeometryIterator & iter) {
    const size_t i = iter.i();
    const size_t k = iter.k();
    size_t k1, k2, l1, l2;
    std::vector<double> tau;
    geom_.localLevels(i, k, k1, k2, tau);
    const size_t kg = geom_.iteratorLevel(i, k);
    const bool nextNode = geom_.iteratorVisits(i, k + 1);
    const std::vector<double> & vals = values.getVals();
    const std::vector<std::string> names = vars_.variables();
    pending_.resize(names.size() * nlevs_);
    size_t idx = 0;
    for (size_t jv = 0; jv < names.size(); ++jv) {
      auto field = fieldSet_.field(names[jv]);
      auto view = atlas::array::make_view<double, 2>(field);
      const bool oceanLevels = view.shape(1) == nlevs_;
      localRange(view.shape(1), nlevs_, k, k1, k2, l1, l2);
      for (size_t l = l1; l < l2; ++l) {
        const double v = vals[idx++];
        if (oceanLevels && l < kg) {
          // shared with the node above, which stored its share
          ASSERT(pendingPoint_ == std::make_pair(i, k - 1));
          view(i, l) = pending_[jv * nlevs_ + l] + tau[l - k1] * v;
        } else if (oceanLevels && l > kg && nextNode) {
          // shared with the node below, which completes it
          pending_[jv * nlevs_ + l] = tau[l - k1] * v;
        } else {
          view(i, l) = v;
        }
      }
      if (geom_.columnIterator()) idx += nlevs_ - (l2 - l1);
      field.set_dirty();
    }
    ASSERT(idx == vals.size());
    pendingPoint_ = std::make_pair(i, k);
  }

  // -----------------------------------------------------------------------------
  /// I/O and diagnostics
  // -----------------------------------------------------------------------------

  void Increment::read(const eckit::Configuration & files) {
    util::DateTime * dtp = &time_;
    soca_increment_read_file_f90(toFortran(), &files, &dtp);
    fieldSet_.set_dirty();  // just in case, i don't trust the fortan code
  }

  // -----------------------------------------------------------------------------

  void Increment::write(const eckit::Configuration & files) const {
    const util::DateTime * dtp = &time_;
    soca_increment_write_file_f90(toFortran(), &files, &dtp);
  }

  // -----------------------------------------------------------------------------

  void Increment::horiz_scales(const eckit::Configuration & config) {
    soca_increment_horiz_scales_f90(toFortran(), &config);
    Log::trace() << "Horiz decorrelation length scales computed." << std::endl;
  }

  // -----------------------------------------------------------------------------

  void Increment::vert_scales(const double & vert) {
    soca_increment_vert_scales_f90(toFortran(), vert);
    Log::trace() << "Vert decorrelation length scales computed." << std::endl;
  }

  // -----------------------------------------------------------------------------

  std::vector<double> Increment::rmsByLevel(const std::string & varname) const {
    throw eckit::NotImplemented("soca::Increment::rmsByLevel not implemented yet", Here());
  }

  // -----------------------------------------------------------------------------

  void Increment::updateFields(const oops::Variables & vars) {
    // remove fields from the fieldset that are no longer in vars
    atlas::FieldSet orig = util::shareFields(fieldSet_);
    fieldSet_.clear();
    for (const auto & v : vars) {
      if (orig.has(v.name())) {
        fieldSet_.add(orig.field(v.name()));
      }
    }

    // update new vars
    vars_ = vars;
    soca_increment_update_fields_f90(toFortran(), vars_);
  }

  // -----------------------------------------------------------------------------

  void Increment::updateFields(const Increment & other) {
    ASSERT(geom_ == other.geom_);
    ASSERT(other.variables() <= vars_);
    for (const auto & otherField : other.fieldSet_) {
      const auto otherView = atlas::array::make_view<double, 2>(otherField);
      auto field = fieldSet_.field(otherField.name());
      auto view = atlas::array::make_view<double, 2>(field);
      for (int jnode = 0; jnode < view.shape(0); ++jnode) {
        for (int jlevel = 0; jlevel < view.shape(1); ++jlevel) {
          view(jnode, jlevel) = otherView(jnode, jlevel);
        }
      }
      field.set_dirty(field.dirty() || otherField.dirty());
    }
  }
}  // namespace soca
