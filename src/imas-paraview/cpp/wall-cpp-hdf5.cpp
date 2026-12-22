// C++ variant of src/imas-paraview/python/wall-python-h5py.py
//
// Reads the Wall GGD (description_ggd/grid_ggd) directly from the HDF5 files of an
// IMAS entry (no IMAS layer), using the header-only reader in src/helpers, builds a
// vtkUnstructuredGrid and writes it to a .vtu file.
//
// Usage: wall-cpp-hdf5 <imas-db-path> <output.vtu>

#include <chrono>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "hdf5_imas_reader.hpp"

#include <vtkCellType.h>
#include <vtkNew.h>
#include <vtkPoints.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLUnstructuredGridWriter.h>

namespace {

using hdf5_imas_reader::Hdf5IMASHelper;
using hdf5_imas_reader::Slice;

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

// Fill vtkPoints from the nodes (objects of dimension 0).
// Assume wall geometry is X, Y, Z (as in wall-cpp-imas).
void fill_vtk_points(const Hdf5IMASHelper& space, vtkPoints* points)
{
    // grid_ggd/space[0]/objects_per_dimension[0]/object (the nodes)
    const auto nodes = space["objects_per_dimension"][0]["object"];
    const std::size_t n = nodes.size();
    std::cout << "INFO: Reading " << n
              << " points from grid_ggd/space[0]/objects_per_dimension[0]\n";

    std::vector<hsize_t> shape;
    const auto geom = nodes[Slice{}]["geometry"].value<double>(&shape);
    if (shape.size() != 2 || shape[1] < 3) throw std::runtime_error("Invalid geometry size!");
    const std::size_t ncols = shape[1];

    points->SetDataTypeToFloat();
    points->SetNumberOfPoints(static_cast<vtkIdType>(n));
    for (std::size_t i = 0; i < n; ++i) {
        points->SetPoint(static_cast<vtkIdType>(i), geom[i * ncols + 0], geom[i * ncols + 1],
                         geom[i * ncols + 2]);
    }
}

// Map an element of the given dimension with n nodes to a VTK cell type
// (same mapping as _get_vtk_cell_type in read_geom_h5py.py).
int vtk_cell_type(int dimension, int n_nodes)
{
    if (dimension == 2) {
        if (n_nodes == 3) return VTK_TRIANGLE;
        if (n_nodes == 4) return VTK_QUAD;
        return VTK_POLYGON;
    }
    if (dimension == 3) {
        switch (n_nodes) {
        case 4: return VTK_TETRA;
        case 5: return VTK_PYRAMID;
        case 6: return VTK_WEDGE;
        case 8: return VTK_HEXAHEDRON;
        default: throw std::runtime_error("Unsupported 3D element (polyhedron)");
        }
    }
    throw std::runtime_error("Unsupported element dimension");
}

// Build the unstructured grid from the 2D faces and 3D volumes of space[0]
// (the same objects as _fill_vtk_cell_array_from_gs2 in read_geom_h5py.py).
void fill_unstructured_grid(const Hdf5IMASHelper& space, vtkPoints* points,
                            vtkUnstructuredGrid* grid)
{
    grid->SetPoints(points);

    const int dimensions[] = {2, 3};
    std::size_t total_cells = 0;
    for (int d : dimensions) total_cells += space["objects_per_dimension"][d]["object"].size();
    grid->Allocate(static_cast<vtkIdType>(total_cells));

    std::vector<vtkIdType> pt_ids;
    for (int d : dimensions) {
        const auto objs = space["objects_per_dimension"][d]["object"];
        const std::size_t n = objs.size();
        if (n == 0) continue;
        std::cout << "INFO: Reading " << n
                  << " elements from space[0]/objects_per_dimension[" << d << "]\n";

        // Number of nodes per object (nodes_SHAPE), and the node indices (1-based).
        const auto npts_per_obj = objs[Slice{}]["nodes_SHAPE"].value<std::int32_t>();
        std::vector<hsize_t> nodes_shape;
        const auto nodes = objs[Slice{}]["nodes"].value<std::int32_t>(&nodes_shape);
        const std::size_t max_cols = nodes_shape.at(1);

        for (std::size_t i = 0; i < n; ++i) {
            const int npts = npts_per_obj[i];
            if (npts < 0 || static_cast<std::size_t>(npts) > max_cols)
                throw std::runtime_error("Invalid number of nodes for element");
            pt_ids.resize(npts);
            for (int j = 0; j < npts; ++j) {
                pt_ids[j] = static_cast<vtkIdType>(nodes[i * max_cols + j]) - 1;  // Fortran -> C
            }
            grid->InsertNextCell(vtk_cell_type(d, npts), npts, pt_ids.data());
        }
    }
}

void write_binary_vtu(vtkUnstructuredGrid* grid, const std::string& filename)
{
    vtkNew<vtkXMLUnstructuredGridWriter> writer;
    writer->SetFileName(filename.c_str());
    writer->SetInputData(grid);
    writer->SetDataModeToBinary();
    writer->Write();
}

} // namespace

int main(int argc, char** argv)
{
    log_stamp("START script");
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <imas-db-path> <output.vtu>\n";
        return 1;
    }
    const std::string path = argv[argc - 2];
    const std::string outfile = argv[argc - 1];

    log_stamp("Starting main");

    try {
        hdf5_imas_reader::Hdf5DBEntry entry(path);
        const auto wall = entry.get("wall");
        log_stamp("Wall HDF5 group opened");

        const auto space = wall["description_ggd"][0]["grid_ggd"][0]["space"][0];

        vtkNew<vtkPoints> points;
        fill_vtk_points(space, points);
        log_stamp("VTK points created");

        vtkNew<vtkUnstructuredGrid> grid;
        fill_unstructured_grid(space, points, grid);
        log_stamp("VTK unstructured grid created");

        write_binary_vtu(grid, outfile);
        log_stamp("VTU file written");
    } catch (const std::exception& e) {
        std::cerr << "ERROR: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
