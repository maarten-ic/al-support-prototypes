// C++ variant of src/imas-paraview/python/solps-python-imas.py
//
// Reads the edge_profiles GGD (grid_ggd, grid_subset and ggd/electrons/temperature)
// from an IMAS entry through the IMAS C++ access layer, builds one vtkUnstructuredGrid
// per grid subset and writes them, with the electron temperature as cell data, to a
// .vtpc file.
//
// Usage: solps-cpp-imas <imas-db-path> <output.vtpc>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "ALClasses.h"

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

// Same mapping as _get_vtk_cell_type in read_geom.py (polyhedra not supported).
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

// Fill vtkPoints from grid_ggd/space[0]/objects_per_dimension[0] (the nodes), honouring
// coordinates_type and the (r, phi) -> (r, z) fix for poloidal geometries, as
// fill_vtk_points in read_geom.py does.
template <typename Space>
void fill_vtk_points(const Space& space, vtkPoints* points)
{
    const auto& nodes = space.objects_per_dimension(0).object;
    const int n = nodes.size();
    std::cout << "INFO: Reading " << n
              << " points from grid_ggd/space[0]/objects_per_dimension[0]\n";

    std::vector<int> coord_indices;
    for (int k = 0; k < space.coordinates_type.size(); ++k)
        coord_indices.push_back(space.coordinates_type(k).index);

    // Old GGD versions set (r, phi) instead of (r, z) for poloidal geometries.
    if (space.geometry_type.name == "Poloidal" && coord_indices.size() == 2 &&
        coord_indices[0] == COORD_R && coord_indices[1] == COORD_PHI) {
        std::cerr << "WARNING: Poloidal geometry with (r, phi) coordinates; reading (r, z)\n";
        coord_indices = {COORD_R, COORD_Z};
    }

    // Position of each coordinate in the geometry array, or -1 if absent.
    auto pos_of = [&](int id) -> int {
        auto it = std::find(coord_indices.begin(), coord_indices.end(), id);
        return it == coord_indices.end() ? -1 : static_cast<int>(it - coord_indices.begin());
    };
    const int pos_x = pos_of(COORD_X), pos_y = pos_of(COORD_Y), pos_z = pos_of(COORD_Z);
    const int pos_r = pos_of(COORD_R), pos_phi = pos_of(COORD_PHI);

    points->SetDataTypeToFloat();
    points->SetNumberOfPoints(n);
    for (int i = 0; i < n; ++i) {
        const auto& g = nodes(i).geometry;
        double x = 0.0, y = 0.0, z = 0.0;
        if (pos_x >= 0) x = g(pos_x);
        if (pos_y >= 0) y = g(pos_y);
        if (pos_z >= 0) z = g(pos_z);
        if (pos_r >= 0) {  // cylindrical coordinates
            const double r = g(pos_r);
            const double phi = pos_phi >= 0 ? g(pos_phi) : 0.0;
            x = r * std::cos(phi);
            y = r * std::sin(phi);
        }
        points->SetPoint(i, x, y, z);
    }
}

// Build the cells of one grid_subset. Each element refers to one object (space,
// dimension, index) whose nodes form the cell (as _fill_vtk_cell_array_from_gs in
// read_geom.py does). Assumes one object per element.
template <typename GridGgd, typename GridSubset>
void fill_cells_from_subset(const GridGgd& grid_ggd, const GridSubset& subset,
                            vtkUnstructuredGrid* grid)
{
    const auto& elements = subset.element;
    const int num_el = elements.size();
    grid->Allocate(num_el);

    std::vector<vtkIdType> pt_ids;
    for (int k = 0; k < num_el; ++k) {
        const auto& object = elements(k).object(0);
        const int obj_space = object.space - 1;          // Fortran -> C indexing
        const int obj_dimension = object.dimension - 1;
        const auto& obj = grid_ggd.space(obj_space).objects_per_dimension(obj_dimension)
                              .object(object.index - 1);

        const auto& nodes = obj.nodes;
        const int npts = nodes.size();
        pt_ids.resize(npts);
        for (int j = 0; j < npts; ++j) pt_ids[j] = nodes(j) - 1;  // Fortran -> C
        grid->InsertNextCell(vtk_cell_type(obj_dimension, npts), npts, pt_ids.data());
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

    IdsNs::IDS ids;
    ids.open("imas:hdf5?path=" + path, OPEN_PULSE);
    // Only load the first time slice (the time array is cheap to read).
    // A time far before the first entry selects the first slice (closest-in-time).
    constexpr double FIRST_SLICE_TIME = -1.0e30;
    // getSlice takes the interpolation mode as a char, but CLOSEST_INTERP is an int code.
    ids._edge_profiles.getSlice(FIRST_SLICE_TIME, static_cast<char>(CLOSEST_INTERP));
    log_stamp("Edge profiles IDS slice loaded");

    const auto& ep = ids._edge_profiles;
    const int time_idx = 0;

    // Extract grid and data of the first time slice
    const auto& grid_ggd = ep.grid_ggd(time_idx);
    vtkNew<vtkPoints> points;
    fill_vtk_points(grid_ggd.space(0), points);
    log_stamp("VTK points created");

    // Load grid subsets
    const int num_subsets = grid_ggd.grid_subset.size();
    std::vector<vtkSmartPointer<vtkUnstructuredGrid>> grids;
    for (int s = 0; s < num_subsets; ++s) {
        auto grid = vtkSmartPointer<vtkUnstructuredGrid>::New();
        grid->SetPoints(points);
        fill_cells_from_subset(grid_ggd, grid_ggd.grid_subset(s), grid.Get());
        grids.push_back(grid);
    }
    log_stamp("VTK unstructured grids created");

    // Load electron temperature for each grid subset
    const auto& electron_temperature = ep.ggd(time_idx).electrons.temperature;
    vtkNew<vtkPartitionedDataSetCollection> output;
    output->SetNumberOfPartitionedDataSets(num_subsets);
    for (int s = 0; s < num_subsets; ++s) {
        const auto& subset = grid_ggd.grid_subset(s);
        auto& grid = grids[s];
        std::string label = subset.identifier.name;
        std::replace(label.begin(), label.end(), ' ', '_');
        output->SetPartition(s, 0, grid.Get());
        output->GetMetaData(s)->Set(vtkCompositeDataSet::NAME(), label.c_str());

        const auto& te = electron_temperature(s).values;
        const int num_values = te.size();
        if (num_values != grid->GetNumberOfCells())
            throw std::runtime_error("Temperature values do not match number of cells");

        vtkNew<vtkDoubleArray> values;
        values->SetName("electron temperature");
        values->SetNumberOfComponents(1);
        values->SetNumberOfTuples(num_values);
        for (int j = 0; j < num_values; ++j) values->SetValue(j, te(j));
        grid->GetCellData()->AddArray(values);
    }
    log_stamp("Electron temperature read");

    write_binary_vtpc(output, outfile);
    log_stamp("VTPC file written");
    return 0;
}
