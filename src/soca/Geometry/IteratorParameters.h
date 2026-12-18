/*
 * (C) Copyright 2026- UCAR.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <vector>

#include "oops/util/parameters/NumericConstraints.h"
#include "oops/util/parameters/Parameter.h"
#include "oops/util/parameters/Parameters.h"
#include "oops/util/parameters/ParameterTraits.h"

namespace soca {

enum class IteratorType {columns, levels, nodes};
enum class IteratorCoordinate {levels, depth};
enum class NodeInterpolation {levels, depth, logDepth};

struct IteratorTypeParameterTraitsHelper {
  typedef IteratorType EnumType;
  static constexpr char enumTypeName[] = "IteratorType";
  static constexpr util::NamedEnumerator<IteratorType> namedValues[] = {
    {IteratorType::columns, "2d"}, {IteratorType::levels, "3d"}, {IteratorType::nodes, "nodes"}
  };
};

struct IteratorCoordinateParameterTraitsHelper {
  typedef IteratorCoordinate EnumType;
  static constexpr char enumTypeName[] = "IteratorCoordinate";
  static constexpr util::NamedEnumerator<IteratorCoordinate> namedValues[] = {
    {IteratorCoordinate::levels, "levels"}, {IteratorCoordinate::depth, "depth"}
  };
};

struct NodeInterpolationParameterTraitsHelper {
  typedef NodeInterpolation EnumType;
  static constexpr char enumTypeName[] = "NodeInterpolation";
  static constexpr util::NamedEnumerator<NodeInterpolation> namedValues[] = {
    {NodeInterpolation::levels, "levels"}, {NodeInterpolation::depth, "depth"},
    {NodeInterpolation::logDepth, "log depth"}
  };
};

}  // namespace soca

namespace oops {

template <>
struct ParameterTraits<soca::IteratorType> :
    public EnumParameterTraits<soca::IteratorTypeParameterTraitsHelper> {};

template <>
struct ParameterTraits<soca::IteratorCoordinate> :
    public EnumParameterTraits<soca::IteratorCoordinateParameterTraitsHelper> {};

template <>
struct ParameterTraits<soca::NodeInterpolation> :
    public EnumParameterTraits<soca::NodeInterpolationParameterTraitsHelper> {};

}  // namespace oops

namespace soca {

/// The geometry's "iterator" block.
class IteratorParameters : public oops::Parameters {
  OOPS_CONCRETE_PARAMETERS(IteratorParameters, oops::Parameters)

 public:
  oops::Parameter<IteratorType> type{"type",
    "2d (columns), 3d (levels) or nodes (a few levels per column)", IteratorType::columns, this};
  oops::Parameter<IteratorCoordinate> verticalCoordinate{"vertical coordinate",
    "coordinate reported to obs localization: levels or depth (m)", IteratorCoordinate::levels,
    this};
  oops::Parameter<std::vector<double>> nodeDepths{"node depths",
    "depths (m) of the vertical nodes below the top level, each mapped to the nearest level", {},
    this};
  oops::Parameter<NodeInterpolation> nodeInterpolation{"node interpolation",
    "coordinate the weights are interpolated in between nodes: levels, depth or log depth",
    NodeInterpolation::logDepth, this};
  oops::Parameter<double> logDepthOffset{"log depth offset",
    "log depth is ln(depth + offset), offset in m", 30.0, this,
    {oops::exclusiveMinConstraint(0.0)}};
};

}  // namespace soca
