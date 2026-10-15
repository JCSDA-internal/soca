/*
 * (C) Copyright 2017-2024 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include <algorithm>
#include <numeric>

#include "atlas/functionspace.h"
#include "atlas/mesh/actions/BuildHalo.h"
#include "atlas/mesh/Mesh.h"
#include "atlas/mesh/MeshBuilder.h"
#include "atlas/output/Gmsh.h"
#include "atlas/option.h"

#include "eckit/config/Configuration.h"
#include "eckit/exception/Exceptions.h"

#include "oops/util/Timer.h"
#include "oops/util/FieldSetHelpers.h"
#include "oops/util/Logger.h"

#include "soca/Geometry/Geometry.h"
#include "soca/Geometry/VerticalCoordinate.h"
#include "soca/Utils/readNcAndInterp.h"

// -----------------------------------------------------------------------------
namespace soca {

  // -----------------------------------------------------------------------------
  Geometry::Geometry(const eckit::Configuration & conf,
                     const eckit::mpi::Comm & comm, const bool gen)
    : comm_(comm),
      fieldsMetadata_(std::make_shared<FieldsMetadata>(conf.getString("fields metadata"))),
      fmsinput_(comm, conf),
      iteratorDimensions_(conf.getInt("iterator dimension", 2)),
      nominalLayerDepths_(conf.getDoubleVector("nominal layer depths", std::vector<double>())),
      logDepthOffset_(conf.getDouble("log depth offset", 10.0))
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

    // Vertical coordinate that the 3D geometry iterator reports (obs-space vertical localization
    // compares it with the obs' vertical coordinate): the level index 1..nlevs set above
    // (default), or the nominal layer depths ("m", for obs depths in metres) or "log depth".
    const std::string iterVertCoord = conf.getString("iterator vertical coordinate", "levels");
    if (iterVertCoord != "levels") {
      auto vVertCoord = atlas::array::make_view<double, 2>(fields_.field("vert_coord"));
      const std::vector<double> coord = verticalCoordinate(iterVertCoord, vVertCoord.shape(1),
                                                           nominalLayerDepths_, logDepthOffset_);
      for (atlas::idx_t jnode = 0; jnode < vVertCoord.shape(0); ++jnode) {
        for (atlas::idx_t jlev = 0; jlev < vVertCoord.shape(1); ++jlev) {
          vVertCoord(jnode, jlev) = coord[jlev];
        }
      }
    }

    // Optionally let the geometry iterator skip dry points ("iterator skip dry points"): land
    // columns, and with 'iterator dimension: 3' every level whose level above is already below the
    // sea floor (conservative: partly wet cells stay). Skipped points are not visited at all, e.g.
    // no LETKF local analysis there.
    if (conf.getBool("iterator skip dry points", false)) {
      const size_t nlevs = fields_["vert_coord"].shape(1);
      const bool byDepth = iteratorDimensions_ == 3;
      if (byDepth && nominalLayerDepths_.size() != nlevs) {
        throw eckit::UserError("'iterator skip dry points' with 'iterator dimension: 3' needs "
                               "'nominal layer depths'", Here());
      }
      const auto vMaskH = atlas::array::make_view<double, 2>(fields_.field("mask_h"));
      const auto vBathy = atlas::array::make_view<double, 2>(fields_.field("sea_floor_depth"));
      const auto ghost = atlas::array::make_view<int, 1>(functionSpace_.ghost());
      atlas::Field fMask = functionSpace_.createField<int>(atlas::option::name("iterator_mask") |
                                                          atlas::option::levels(nlevs));
      auto vMask = atlas::array::make_view<int, 2>(fMask);
      size_t nvisit = 0, nall = 0;
      for (atlas::idx_t jnode = 0; jnode < vMask.shape(0); ++jnode) {
        for (size_t jlev = 0; jlev < nlevs; ++jlev) {
          const bool wet = vMaskH(jnode, 0) > 0.0 &&
              (!byDepth || jlev == 0 || nominalLayerDepths_[jlev - 1] < vBathy(jnode, 0));
          vMask(jnode, jlev) = wet ? 1 : 0;
          if (!ghost(jnode) && (byDepth || jlev == 0)) {
            nall++;
            if (wet) nvisit++;
          }
        }
      }
      // a PE with no wet point keeps its first owned point, so that it still has an iterator
      // point (e.g. for the LETKF's obs patch center)
      if (nvisit == 0) {
        atlas::idx_t jnode = 0;
        while (jnode < vMask.shape(0) && ghost(jnode)) jnode++;
        if (jnode < vMask.shape(0)) vMask(jnode, 0) = 1;
      }
      fields_.add(fMask);
      comm_.allReduceInPlace(nvisit, eckit::mpi::sum());
      comm_.allReduceInPlace(nall, eckit::mpi::sum());
      oops::Log::info() << "Geometry: iterator skips dry points, visits " << nvisit << " of "
                        << nall << " points" << std::endl;
    }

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
      iteratorDimensions_(other.iteratorDimensions_),
      nominalLayerDepths_(other.nominalLayerDepths_),
      logDepthOffset_(other.logDepthOffset_) {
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
    // with "iterator skip dry points", start at the first point the iterator visits
    if (idx < ghost.size() && fields_.has("iterator_mask") &&
        atlas::array::make_view<int, 2>(fields_["iterator_mask"])(idx, 0) == 0) ++iter;
    return iter;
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
    const size_t nlevs = fields_["vert_coord"].shape(1);
    return verticalCoordinate(vertcoord, nlevs, nominalLayerDepths_, logDepthOffset_);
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
