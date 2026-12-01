/*
 * (C) Copyright 2017-2024 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#ifndef SOCA_GEOMETRY_GEOMETRY_H_
#define SOCA_GEOMETRY_GEOMETRY_H_

#include <fstream>
#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "atlas/field.h"
#include "atlas/functionspace.h"
#include "atlas/util/KDTree.h"

#include "eckit/config/Configuration.h"
#include "eckit/config/LocalConfiguration.h"
#include "eckit/mpi/Comm.h"

#include "soca/Fields/FieldsMetadata.h"
#include "soca/Fortran.h"
#include "soca/Geometry/FmsInput.h"
#include "soca/Geometry/GeometryFortran.h"
#include "soca/Geometry/IteratorParameters.h"
#include "soca/GeometryIterator/GeometryIterator.h"

#include "oops/util/ObjectCounter.h"
#include "oops/util/Printable.h"

// Forward declarations
namespace atlas {
  class FieldSet;
  class FunctionSpace;
  namespace functionspace {
    class PointCloud;
  }
}
namespace oops {
  class Variables;
}

// -----------------------------------------------------------------------------

namespace soca {

  /// Geometry handles geometry for SOCA model.
  class Geometry : public util::Printable,
    private util::ObjectCounter<Geometry> {
   public:
      static const std::string classname() {return "soca::Geometry";}

      explicit Geometry(const eckit::Configuration &, const eckit::mpi::Comm &, const bool = false);
      ~Geometry();

      bool levelsAreTopDown() const {return true;}

      GeometryIterator begin() const;
      GeometryIterator end() const;

      /// Maximum number of vertical points per column the iterator visits.
      size_t iteratorLevels() const {return iterLevels_;}
      /// Model level (0-based) of the iterator's point (i, k).
      size_t iteratorLevel(const size_t i, const size_t k) const;
      /// False on land, at ghost points and below the sea floor.
      bool iteratorVisits(const size_t i, const size_t k) const {return k < iterCount_[i];}
      bool columnIterator() const {return iterType_ == IteratorType::columns;}
      /// Levels k1..k2 that the iterator's point (i, k) covers in Increment::get/setLocal, and
      /// their weights tau[k - k1] (all 1 except between vertical nodes).
      void localLevels(const size_t i, const size_t k, size_t & k1, size_t & k2,
                       std::vector<double> & tau) const;
      std::vector<size_t> variableSizes(const oops::Variables & vars) const;
      std::vector<double> verticalCoord(std::string &) const;

      int& toFortran() {return keyGeom_;}
      const int& toFortran() const {return keyGeom_;}
      const eckit::mpi::Comm & getComm() const {return comm_;}

      const atlas::functionspace::NodeColumns & functionSpace() const {return functionSpace_;}
      atlas::functionspace::NodeColumns & functionSpace() {return functionSpace_;}
      const atlas::FieldSet & fields() const {return fields_;}
      atlas::FieldSet & fields() {return fields_;}

      const FieldMetadata & fieldMetadata(const std::string & name) const {
        return (*fieldsMetadata_)[name];}

      friend bool operator==(const Geometry& lhs, const Geometry& rhs);
      friend bool operator!=(const Geometry& lhs, const Geometry& rhs);

   private:
      Geometry(const Geometry &);
      void mask(std::vector<double> &, const bool, const char) const;
      Geometry & operator=(const Geometry &);
      void print(std::ostream &) const;
      void setupIterator(const eckit::Configuration &);

      int keyGeom_;
      const eckit::mpi::Comm & comm_;
      FmsInput fmsinput_;
      atlas::functionspace::NodeColumns functionSpace_;
      std::shared_ptr<FieldsMetadata> fieldsMetadata_;
      atlas::FieldSet fields_;
      IteratorType iterType_;
      std::vector<size_t> lastWet_;                   // last level above the sea floor
      std::vector<size_t> iterCount_;                 // vertical points visited, per column
      size_t iterLevels_;                             // max of iterCount_ over all columns
      std::vector<std::vector<size_t>> nodeLevels_;   // vertical nodes of each column
      std::vector<std::vector<double>> nodeCoord_;    // coordinate the nodes are interpolated in
      std::string uid_;
  };
  // -----------------------------------------------------------------------------

}  // namespace soca

#endif  // SOCA_GEOMETRY_GEOMETRY_H_
