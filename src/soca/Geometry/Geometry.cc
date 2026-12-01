/*
 * (C) Copyright 2017-2024 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include <algorithm>
#include <cmath>
#include <numeric>

#include "atlas/functionspace.h"
#include "atlas/mesh/actions/BuildHalo.h"
#include "atlas/mesh/Mesh.h"
#include "atlas/mesh/MeshBuilder.h"
#include "atlas/output/Gmsh.h"

#include "eckit/config/Configuration.h"
#include "eckit/exception/Exceptions.h"

#include "oops/util/Timer.h"
#include "oops/util/FieldSetHelpers.h"
#include "oops/util/Logger.h"

#include "soca/Geometry/Geometry.h"
#include "soca/Geometry/IteratorParameters.h"
#include "soca/Geometry/VerticalNodes.h"
#include "soca/Utils/readNcAndInterp.h"

// -----------------------------------------------------------------------------
namespace soca {

  // layers thinner than this (m) are vanished
  constexpr double kVanishedThickness = 0.01;

  // -----------------------------------------------------------------------------
  Geometry::Geometry(const eckit::Configuration & conf,
                     const eckit::mpi::Comm & comm, const bool gen)
    : comm_(comm),
      fieldsMetadata_(std::make_shared<FieldsMetadata>(conf.getString("fields metadata"))),
      fmsinput_(comm, conf)
  {
    fmsinput_.updateNameList();

    // Create the grid decomposition from MOM6.
    // Also either use MOM6 to generate the grid fields, or read precomputed values in.
    soca_geo_setup_f90(keyGeom_, &conf, &comm, gen);

    // setup the atlas functionSpace
    {
      using atlas::gidx_t;
      using atlas::idx_t;

      // get the number of nodes and cells owned by this PE
      int num_nodes;
      int num_quad_elements;
      soca_geo_get_mesh_size_f90(keyGeom_, num_nodes, num_quad_elements);

      // get the mesh connectivity from the soca fortran
      std::vector<double> lons(num_nodes);
      std::vector<double> lats(num_nodes);
      std::vector<int> ghosts(num_nodes);
      std::vector<int> global_indices(num_nodes);
      std::vector<int> remote_indices(num_nodes);
      std::vector<int> partitions(num_nodes);
      const int num_quad_nodes = num_quad_elements * 4;
      std::vector<int> raw_quad_nodes(num_quad_nodes);
      soca_geo_gen_mesh_f90(keyGeom_,
        num_nodes, lons.data(), lats.data(), ghosts.data(), global_indices.data(),
        remote_indices.data(), partitions.data(),
        num_quad_nodes, raw_quad_nodes.data());

      // calculate per-PE global quad numbering offset
      std::vector<int> num_elements_per_rank(comm_.size());
      comm_.allGather(num_quad_elements, num_elements_per_rank.begin(),
                      num_elements_per_rank.end());
      int global_element_index = 0;
      for (size_t i = 0; i < comm_.rank(); ++i) {
        global_element_index += num_elements_per_rank[i];
      }

      // convert some of the temporary arrays into a form atlas expects
      std::vector<gidx_t> atlas_global_indices(num_nodes);
      std::transform(global_indices.begin(), global_indices.end(), atlas_global_indices.begin(),
        [](const int index) {return atlas::gidx_t{index};});
      std::vector<idx_t> atlas_remote_indices(num_nodes);
      std::transform(remote_indices.begin(), remote_indices.end(), atlas_remote_indices.begin(),
        [](const int index) {return atlas::idx_t{index};});
      std::vector<std::array<gidx_t, 3>> tri_boundary_nodes{};  // MOM does not have triangles
      std::vector<gidx_t> tri_global_indices{};  // MOM does not have triangles
      std::vector<std::array<gidx_t, 4>> quad_boundary_nodes(num_quad_elements);
      std::vector<gidx_t> quad_global_indices(num_quad_elements);
      for (size_t quad = 0; quad < num_quad_elements; ++quad) {
        for (size_t i = 0; i < 4; ++i) {
          quad_boundary_nodes[quad][i] = raw_quad_nodes[4*quad + i];
        }
        quad_global_indices[quad] = global_element_index++;
      }

      // build the mesh!
      const atlas::idx_t remote_index_base = 1;  // 1-based indexing from Fortran
      eckit::LocalConfiguration config{};
      config.set("mpi_comm", comm_.name());
      const atlas::mesh::MeshBuilder mesh_builder{};
      atlas::Mesh mesh = mesh_builder(
        lons, lats, ghosts,
        atlas_global_indices, atlas_remote_indices, remote_index_base, partitions,
        tri_boundary_nodes, tri_global_indices,
        quad_boundary_nodes, quad_global_indices, config);
      atlas::mesh::actions::build_halo(mesh, 1);
      functionSpace_ = atlas::functionspace::NodeColumns(mesh, config);

      // optionally save output for viewing with gmsh
      if (conf.getBool("gmsh save", false)) {
        std::string filename = conf.getString("gmsh filename", "out.msh");
        atlas::output::Gmsh gmsh(filename,
            atlas::util::Config("coordinates", "xyz")
            | atlas::util::Config("ghost", true));  // enables viewing halos per task
        gmsh.write(mesh);
      }
    }

    // Set ATLAS function space in Fortran, and either generate some of the atlas fields
    // if "gen" is set, otherwise those fields will be read in from the gridspec file
    soca_geo_init_atlas_f90(keyGeom_, functionSpace_.get(), fields_.get(), &conf, gen);

    setupIterator(conf);

    // fill in parts of the fieldset from the C++ side here
    if (gen) {
      // calculate rossby radius
      std::string rossbyFile = conf.getString("rossby file");
      auto results = readNcAndInterp(rossbyFile, {"rossby_radius"}, functionSpace_);
      fields_.add(results.field(0));
    }

    // write output
    if (gen) {
      soca_geo_write_f90(keyGeom_, &conf);
    }

    // create a uid for the geometry for later comparison
    uid_ = util::getGridUid(functionSpace_);
  }

  // -----------------------------------------------------------------------------
  Geometry::Geometry(const Geometry & other)
    : comm_(other.comm_),
      fieldsMetadata_(other.fieldsMetadata_),
      fmsinput_(other.fmsinput_),
      iterType_(other.iterType_),
      lastWet_(other.lastWet_),
      iterCount_(other.iterCount_),
      iterLevels_(other.iterLevels_),
      nodeLevels_(other.nodeLevels_),
      nodeCoord_(other.nodeCoord_) {
    throw eckit::Exception("Geometry copy constructor is not implemented");
  }

  // -----------------------------------------------------------------------------
  Geometry::~Geometry() {
    soca_geo_delete_f90(keyGeom_);
  }

  // -----------------------------------------------------------------------------

  GeometryIterator Geometry::begin() const {
    // find the first non ghost point
    const auto & ghost = atlas::array::make_view<int, 1>(functionSpace_.ghost());
    size_t idx = 0;
    while (idx < ghost.size() && ghost(idx)) idx++;
    GeometryIterator iter(*this, idx, 0);
    // skip dry points
    if (idx < ghost.size() && !iteratorVisits(idx, 0)) ++iter;
    return iter;
  }

  // -----------------------------------------------------------------------------

  void Geometry::setupIterator(const eckit::Configuration & conf) {
    if (conf.has("iterator dimension")) {
      throw eckit::UserError("'iterator dimension: N' is replaced by 'iterator: {type: Nd}'",
                             Here());
    }
    IteratorParameters params;
    params.validateAndDeserialize(conf.getSubConfiguration("iterator"));
    iterType_ = params.type.value();
    const bool depthCoord = params.verticalCoordinate.value() == IteratorCoordinate::depth;
    const bool hasThickness = fields_.has("layer_thickness");
    if (!hasThickness && (depthCoord || iterType_ == IteratorType::nodes)) {
      throw eckit::UserError("iterator 'vertical coordinate: depth' and 'type: nodes' need "
                             "'layer thickness file' in the geometry", Here());
    }

    // last wet level, depths and nodes of each column
    const size_t nlevs = fields_["vert_coord"].shape(1);
    const size_t npts = functionSpace_.size();
    lastWet_.assign(npts, nlevs - 1);  // without layer thickness, every level is wet
    if (hasThickness) {
      const auto vThick = atlas::array::make_view<double, 2>(fields_["layer_thickness"]);
      auto vVertCoord = atlas::array::make_view<double, 2>(fields_["vert_coord"]);
      if (iterType_ == IteratorType::nodes) {
        nodeLevels_.resize(npts);
        nodeCoord_.resize(npts);
      }
      std::vector<double> depth(nlevs), coord(nlevs);
      for (size_t i = 0; i < npts; ++i) {
        // layer-centre depths; the last wet level is the deepest layer that is not vanished
        double top = 0.0;
        lastWet_[i] = 0;
        for (size_t k = 0; k < nlevs; ++k) {
          depth[k] = top + 0.5 * vThick(i, k);
          top += vThick(i, k);
          if (vThick(i, k) > kVanishedThickness) lastWet_[i] = k;
        }
        if (depthCoord) {
          for (size_t k = 0; k < nlevs; ++k) vVertCoord(i, k) = depth[k];
        }
        if (iterType_ == IteratorType::nodes) {
          nodeLevels_[i] = nodeLevels(depth, lastWet_[i], params.nodeDepths.value());
          for (size_t k = 0; k < nlevs; ++k) {
            switch (params.nodeInterpolation.value()) {
              case NodeInterpolation::levels:   coord[k] = k + 1.0; break;
              case NodeInterpolation::depth:    coord[k] = depth[k]; break;
              case NodeInterpolation::logDepth:
                coord[k] = std::log(depth[k] + params.logDepthOffset.value()); break;
            }
          }
          nodeCoord_[i] = coord;
        }
      }
    }

    // vertical points visited in each column: none on land and at ghost points (mask_h is not
    // halo-exchanged), and none below the sea floor
    const auto ghost = atlas::array::make_view<int, 1>(functionSpace_.ghost());
    const auto vMaskH = atlas::array::make_view<double, 2>(fields_["mask_h"]);
    iterCount_.assign(npts, 0);
    size_t firstOwned = npts;
    for (size_t i = 0; i < npts; ++i) {
      if (ghost(i)) continue;
      firstOwned = std::min(firstOwned, i);
      if (vMaskH(i, 0) <= 0.0) continue;
      iterCount_[i] = iterType_ == IteratorType::columns ? 1
                    : iterType_ == IteratorType::levels ? lastWet_[i] + 1 : nodeLevels_[i].size();
    }
    // keep one point on all-land PEs: the LETKF averages the iterator points to find each PE's
    // obs patch center, which fails for an empty iterator
    size_t nvisit = std::accumulate(iterCount_.begin(), iterCount_.end(), size_t(0));
    if (nvisit == 0 && firstOwned < npts) {
      iterCount_[firstOwned] = 1;
      nvisit = 1;
    }
    iterLevels_ = std::max<size_t>(1, *std::max_element(iterCount_.begin(), iterCount_.end()));
    comm_.allReduceInPlace(nvisit, eckit::mpi::sum());
    oops::Log::info() << "Geometry: iterator visits " << nvisit
                      << " points (land" << (hasThickness ? " and below the sea floor" : "")
                      << " skipped)" << std::endl;
  }

  // -----------------------------------------------------------------------------

  size_t Geometry::iteratorLevel(const size_t i, const size_t k) const {
    return iterType_ == IteratorType::nodes ? nodeLevels_[i][k] : k;
  }

  // -----------------------------------------------------------------------------

  void Geometry::localLevels(const size_t i, const size_t k, size_t & k1, size_t & k2,
                             std::vector<double> & tau) const {
    if (iterType_ == IteratorType::columns) {
      k1 = 0;
      k2 = lastWet_[i];
      tau.assign(k2 + 1, 1.0);
    } else if (iterType_ == IteratorType::levels) {
      k1 = k2 = k;
      tau.assign(1, 1.0);
    } else {
      nodeHatSupport(nodeCoord_[i], nodeLevels_[i], lastWet_[i], k, k1, k2, tau);
    }
  }

  // -----------------------------------------------------------------------------

  GeometryIterator Geometry::end() const {
    return GeometryIterator(*this, functionSpace_.size(), 0);
  }

  // -----------------------------------------------------------------------------
  std::vector<size_t> Geometry::variableSizes(
      const oops::Variables & vars) const {
    std::vector<size_t> lvls(vars.size());
    soca_geo_get_num_levels_f90(toFortran(), vars, lvls.size(), lvls.data());
    return lvls;
  }

  // -----------------------------------------------------------------------------
  std::vector<double> Geometry::verticalCoord(std::string & vertcoord) const {
    if (vertcoord != "levels") {
      throw eckit::NotImplemented("Vertical coordinate not supported. Only 'levels' "
        "vertical coordinate currently supported.", Here());
    }
    const size_t nlevs = fields_["vert_coord"].shape(1);
    std::vector<double> coords(nlevs);
    std::iota(coords.begin(), coords.end(), 1.0);
    return coords;
  }

  // -----------------------------------------------------------------------------
  void Geometry::print(std::ostream & os) const {
    // TODO(Travis): Implement this correctly.
  }

  // -----------------------------------------------------------------------------
  bool operator==(const Geometry& lhs, const Geometry& rhs) {
    return lhs.uid_ == rhs.uid_;
  }

  // -----------------------------------------------------------------------------
  bool operator!=(const Geometry& lhs, const Geometry& rhs) {
    return !(lhs == rhs);
  }

}  // namespace soca
