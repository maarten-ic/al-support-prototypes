// C++ variant of src/imas-paraview/python/solps-python-h5py.py
//
// Reads the edge_profiles GGD (grid_ggd, grid_subset and ggd/electrons/temperature)
// directly from the HDF5 files of an IMAS entry (no IMAS layer), using the header-only
// reader in src/helpers. Writes one partition per grid subset, with the electron
// temperature as cell data, to a .vtpc file.
//
// Usage: solps-cpp-hdf5 <imas-db-path> <output.vtpc>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "hdf5_imas_reader.hpp"

#include <vtkCellData.h>
#include <vtkCellType.h>
#include <vtkCompositeDataSet.h>
#include <vtkInformation.h>
#include <vtkDoubleArray.h>
#include <vtkNew.h>
#include <vtkPartitionedDataSetCollection.h>
#include <vtkPoints.h>
#include <vtkSmartPointer.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLPartitionedDataSetCollectionWriter.h>

namespace {

using hdf5_imas_reader::Hdf5DBEntry;
using hdf5_imas_reader::Hdf5IMASHelper;
using hdf5_imas_reader::Slice;

// IMAS coordinate_identifier values (from imas.identifiers.coordinate_identifier).
constexpr int COORD_X = 1;
constexpr int COORD_Y = 2;
constexpr int COORD_Z = 3;
constexpr int COORD_R = 4;
constexpr int COORD_PHI = 5;

long long now_ns()
{
    return std::chrono::duration_cast<std::chrono::nanoseconds>(
               std::chrono::system_clock::now().time_since_epoch())
        .count();
}

void log_stamp(const char* msg)
{
    std::printf("%lld %s\n", now_ns(), msg);
    std::fflush(stdout);
}

// Same mapping as _get_vtk_cell_type in read_geom_h5py.py (polyhedra not supported).
int vtk_cell_type(int dimension, int n_nodes)
{
    switch (dimension) {
    case 0: return VTK_VERTEX;
    case 1: return n_nodes == 2 ? VTK_LINE : VTK_POLY_LINE;
    case 2:
        if (n_nodes == 3) return VTK_TRIANGLE;
        if (n_nodes == 4) return VTK_QUAD;
        return VTK_POLYGON;
    case 3:
        switch (n_nodes) {
        case 4: return VTK_TETRA;
        case 5: return VTK_PYRAMID;
        case 6: return VTK_WEDGE;
        case 8: return VTK_HEXAHEDRON;
        default: throw std::runtime_error("Polyhedra are not supported");
        }
    default: throw std::runtime_error("Unsupported element dimension");
    }
}

// Fill vtkPoints from grid_ggd/space[0]/objects_per_dimension[0]/object, honouring
// coordinates_type (as fill_vtk_points in read_geom_h5py.py does).
void fill_vtk_points(const Hdf5IMASHelper& space, vtkPoints* points)
{
    const auto objs = space["objects_per_dimension"][0]["object"];
    const std::size_t n = objs.size();
    std::cout << "INFO: Reading " << n
              << " points from grid_ggd/space[0]/objects_per_dimension[0]\n";

    // coordinates_type is an INT_1D in DD3, and an AoS of identifiers (with an index
    // field) in later DDs. Try the INT_1D layout first, then the AoS one.
    std::vector<std::int32_t> coord_types;
    try {
        coord_types = space["coordinates_type"].value<std::int32_t>();
    } catch (const std::runtime_error&) {
        coord_types = space["coordinates_type"][Slice{}]["index"].value<std::int32_t>();
    }
    std::vector<int> coord_indices(coord_types.begin(), coord_types.end());
    auto pos_of = [&](int id) -> int {
        for (std::size_t k = 0; k < coord_indices.size(); ++k)
            if (coord_indices[k] == id) return k;
        return -1;
    };
    const int pos_x = pos_of(COORD_X), pos_y = pos_of(COORD_Y), pos_z = pos_of(COORD_Z);
    const int pos_r = pos_of(COORD_R), pos_phi = pos_of(COORD_PHI);

    std::vector<hsize_t> shape;
    const auto geom = objs[Slice{}]["geometry"].value<double>(&shape);
    if (shape.size() != 2 || shape[1] < coord_indices.size())
        throw std::runtime_error("Invalid geometry shape for grid_ggd objects");
    const std::size_t ncols = shape[1];

    points->SetDataTypeToFloat();
    points->SetNumberOfPoints(n);
    for (std::size_t i = 0; i < n; ++i) {
        const double* g = geom.data() + i * ncols;
        double x = 0.0, y = 0.0, z = 0.0;
        if (pos_x >= 0) x = g[pos_x];
        if (pos_y >= 0) y = g[pos_y];
        if (pos_z >= 0) z = g[pos_z];
        if (pos_r >= 0) {  // cylindrical coordinates
            const double r = g[pos_r];
            const double phi = pos_phi >= 0 ? g[pos_phi] : 0.0;
            x = r * std::cos(phi);
            y = r * std::sin(phi);
        }
        points->SetPoint(i, x, y, z);
    }
}

// Build the grid of one grid_subset: each element refers to one object (space,
// dimension, index), whose nodes are copied into a cell (same as
// _fill_vtk_cell_array_from_gs in read_geom_h5py.py).
void fill_cells_from_subset(const Hdf5IMASHelper& grid_ggd, std::size_t subset_idx,
                            vtkUnstructuredGrid* grid)
{
    const auto gs = grid_ggd["grid_subset"][subset_idx];
    const std::size_t num_el = gs["element"].size();
    grid->Allocate(num_el);
    if (num_el == 0) return;

    // Assume one object per element, and that all objects share space and dimension.
    // Elements are padded to the largest subset: only read the first num_el (as [:n] in Python).
    const auto obj0 = gs["element"][Slice{0, num_el}]["object"][0];
    const auto spaces = obj0["space"].value<std::int32_t>();
    const auto dims = obj0["dimension"].value<std::int32_t>();
    const auto indices = obj0["index"].value<std::int32_t>();
    if (spaces.size() != num_el || dims.size() != num_el || indices.size() != num_el)
        throw std::runtime_error("Unexpected element/object layout in grid_subset");
    if (spaces[0] != spaces.back() || dims[0] != dims.back())
        throw std::runtime_error("Elements of a grid_subset must share space and dimension");

    const int obj_space = spaces[0] - 1;
    const int obj_dimension = dims[0] - 1;
    const auto objects = grid_ggd["space"][obj_space]["objects_per_dimension"][obj_dimension]["object"];
    const auto nodes_helper = objects[Slice{}]["nodes"];

    // Node ids of all objects (padded to the largest object) and their node counts.
    std::vector<hsize_t> nodes_shape;
    const auto node_ids = nodes_helper.value<std::int32_t>(&nodes_shape);
    const auto npts_per_obj = nodes_helper.shape();
    if (nodes_shape.size() != 2 || npts_per_obj.size() != nodes_shape[0])
        throw std::runtime_error("Unexpected nodes layout in grid_ggd objects");
    const std::size_t max_cols = nodes_shape[1];

    std::vector<vtkIdType> pt_ids;
    for (std::size_t k = 0; k < num_el; ++k) {
        const std::size_t idx = indices[k] - 1;  // Fortran -> C
        const auto npt = static_cast<std::size_t>(npts_per_obj.at(idx));
        if (npt > max_cols) throw std::runtime_error("Invalid number of nodes for object");
        pt_ids.resize(npt);
        for (std::size_t j = 0; j < npt; ++j)
            pt_ids[j] = node_ids[idx * max_cols + j] - 1;
        grid->InsertNextCell(vtk_cell_type(obj_dimension, npt),
                             npt, pt_ids.data());
    }
}

void write_binary_vtpc(vtkPartitionedDataSetCollection* collection, const std::string& filename)
{
    vtkNew<vtkXMLPartitionedDataSetCollectionWriter> writer;
    writer->SetFileName(filename.c_str());
    writer->SetInputData(collection);
    writer->SetDataModeToBinary();
    writer->Write();
}

} // namespace

int main(int argc, char** argv)
{
    log_stamp("START script");
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <imas-db-path> <output.vtpc>\n";
        return 1;
    }
    const std::string path = argv[argc - 2];
    const std::string outfile = argv[argc - 1];

    log_stamp("Starting main");

    try {
        Hdf5DBEntry entry(path);
        const auto ep = entry.get("edge_profiles");
        log_stamp("Edge profiles group opened");
        const std::int64_t time_idx = 0;

        // Extract grid and data of the first time slice
        const auto grid_ggd = ep["grid_ggd"][time_idx];
        vtkNew<vtkPoints> points;
        fill_vtk_points(grid_ggd["space"][0], points);
        log_stamp("VTK points created");

        // Load grid subsets
        const std::size_t num_subsets = grid_ggd["grid_subset"].size();
        std::vector<vtkSmartPointer<vtkUnstructuredGrid>> grids;
        for (std::size_t s = 0; s < num_subsets; ++s) {
            auto grid = vtkSmartPointer<vtkUnstructuredGrid>::New();
            grid->SetPoints(points);
            fill_cells_from_subset(grid_ggd, s, grid);
            grids.push_back(grid);
        }
        log_stamp("VTK unstructured grids created");

        // Electron temperature for each grid subset: padded 2D values and valid sizes.
        const auto temperature = ep["ggd"][time_idx]["electrons"]["temperature"];
        std::vector<hsize_t> te_shape;
        const auto te_values = temperature[Slice{}]["values"].value<double>(&te_shape);
        const auto te_sizes = temperature[Slice{}]["values"].shape();
        if (te_shape.size() != 2 || te_sizes.size() != te_shape[0])
            throw std::runtime_error("Unexpected electron temperature layout");
        const std::size_t te_cols = te_shape[1];

        vtkNew<vtkPartitionedDataSetCollection> output;
        output->SetNumberOfPartitionedDataSets(num_subsets);
        for (std::size_t s = 0; s < num_subsets; ++s) {
            auto& grid = grids[s];
            std::string label = grid_ggd["grid_subset"][s]
                                    ["identifier"]["name"].strings().at(0);
            std::replace(label.begin(), label.end(), ' ', '_');
            output->SetPartition(s, 0, grid.Get());
            output->GetMetaData(s)
                ->Set(vtkCompositeDataSet::NAME(), label.c_str());

            const auto num_values = static_cast<std::size_t>(te_sizes[s]);
            if (num_values > te_cols) throw std::runtime_error("Temperature size out of range");
            if (static_cast<vtkIdType>(num_values) != grid->GetNumberOfCells())
                throw std::runtime_error("Temperature values do not match number of cells");

            vtkNew<vtkDoubleArray> values;
            values->SetName("electron temperature");
            values->SetNumberOfComponents(1);
            values->SetNumberOfTuples(num_values);
            for (std::size_t j = 0; j < num_values; ++j)
                values->SetValue(j, te_values[s * te_cols + j]);
            grid->GetCellData()->AddArray(values);
        }
        log_stamp("Electron temperature read");

        write_binary_vtpc(output, outfile);
        log_stamp("VTPC file written");
    } catch (const std::exception& e) {
        std::cerr << "ERROR: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
