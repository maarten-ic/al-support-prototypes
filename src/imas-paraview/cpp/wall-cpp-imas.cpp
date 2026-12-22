// C++ variant of src/imas-paraview/wall-python-imas.py
//
// Reads the Wall IDS (grid_ggd) from an IMAS HDF5 entry, builds a
// vtkUnstructuredGrid and writes it to a .vtu file.
//
// Usage: wall-cpp-imas <imas-db-path> <output.vtu>

#include <chrono>
#include <cstdio>
#include <iostream>
#include <string>

#include "ALClasses.h"

#include <vtkCellType.h>
#include <vtkIdList.h>
#include <vtkNew.h>
#include <vtkPoints.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLUnstructuredGridWriter.h>

namespace {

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

// Map an element with n nodes to a VTK cell type.
int vtk_cell_type(int n_nodes)
{
    switch (n_nodes) {
    case 1: return VTK_VERTEX;
    case 2: return VTK_LINE;
    case 3: return VTK_TRIANGLE;
    case 4: return VTK_QUAD;
    default: return VTK_POLYGON;
    }
}

// Fill vtkPoints from wall.description_ggd(0).grid_ggd(0).space(0).objects_per_dimension(0)
// (the nodes). Assume wall geometry is X, Y, Z (which is the case for the IDSs
// that we test)
void fill_vtk_points(const IdsNs::IDS& ids, vtkPoints* points)
{
    const auto& nodes =
        ids._wall.description_ggd(0).grid_ggd(0).space(0).objects_per_dimension(0).object;
    const int n = nodes.size();
    std::cout << "INFO: Reading " << n
              << " points from grid_ggd/space[0]/objects_per_dimension[0]\n";
    points->SetNumberOfPoints(n);
    for (int i = 0; i < n; ++i) {
        const auto& geometry = nodes(i).geometry;
        if (nodes(i).geometry.size() != 3) throw std::runtime_error("Invalid geometry size!");
        points->SetPoint(i, geometry(0), geometry(1), geometry(2));
    }
}

// Build the unstructured grid from objects_per_dimension(2) (faces).
void fill_unstructured_grid(const IdsNs::IDS& ids, vtkPoints* points, vtkUnstructuredGrid* grid)
{
    const auto& elements =
        ids._wall.description_ggd(0).grid_ggd(0).space(0).objects_per_dimension(2).object;
    const int n = elements.size();
    std::cout << "INFO: Reading " << n
              << " elements from space[0]/objects_per_dimension[2]\n";

    grid->SetPoints(points);
    grid->Allocate(n);

    vtkNew<vtkIdList> cell_ids;
    for (int i = 0; i < n; ++i) {
        const auto& nodes = elements(i).nodes;
        const int n_nodes = nodes.size();
        cell_ids->SetNumberOfIds(n_nodes);
        for (int j = 0; j < n_nodes; ++j) {
            cell_ids->SetId(j, nodes(j) - 1);  // Fortran -> C indexing
        }
        grid->InsertNextCell(vtk_cell_type(n_nodes), cell_ids);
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

    IdsNs::IDS ids;
    ids.open("imas:hdf5?path=" + path, OPEN_PULSE);
    ids._wall.get();
    log_stamp("Wall IDS loaded");

    vtkNew<vtkPoints> points;
    fill_vtk_points(ids, points);
    log_stamp("VTK points created");

    vtkNew<vtkUnstructuredGrid> grid;
    fill_unstructured_grid(ids, points, grid);
    log_stamp("VTK unstructured grid created");

    write_binary_vtu(grid, outfile);
    log_stamp("VTU file written");
    return 0;
}
