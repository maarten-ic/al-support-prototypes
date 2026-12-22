// C++ variant of src/imas-paraview/python/wall-python-h5py.py
//
// Reads the Wall GGD (description_ggd/grid_ggd) directly from the HDF5 file
// <imas-db-path>/wall.h5 (no IMAS layer), builds a vtkUnstructuredGrid and
// writes it to a .vtu file.
//
// Usage: wall-cpp-hdf5 <imas-db-path> <output.vtu>

#include <chrono>
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <hdf5.h>

#include <vtkCellType.h>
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

// Dataset names as they appear in the HDF5 file (see `h5ls -r wall.h5`).
// The "[]" and "&" characters are part of the literal dataset names.
const std::string kGroup = "/wall/";
const std::string kSpace = "description_ggd[]&grid_ggd[]&space[]&";
const std::string kDims = kGroup + kSpace + "objects_per_dimension[]&";
const std::string kObj = kDims + "object[]&";

// RAII wrapper around an HDF5 object id that is closed on scope exit.
class H5Handle {
public:
    explicit H5Handle(hid_t id, const char* what) : id_(id)
    {
        if (id_ < 0) throw std::runtime_error(std::string("HDF5 failed to open ") + what);
    }
    ~H5Handle() { H5Idec_ref(id_); }
    H5Handle(const H5Handle&) = delete;
    H5Handle& operator=(const H5Handle&) = delete;
    hid_t get() const { return id_; }

private:
    hid_t id_;
};

// Shape of a dataset, e.g. {1, 1, 1, 4, 520323, 3} for an object geometry.
std::vector<hsize_t> dataset_shape(hid_t file, const std::string& name)
{
    H5Handle dset(H5Dopen2(file, name.c_str(), H5P_DEFAULT), name.c_str());
    H5Handle space(H5Dget_space(dset.get()), "dataspace");
    std::vector<hsize_t> dims(H5Sget_simple_extent_ndims(space.get()));
    H5Sget_simple_extent_dims(space.get(), dims.data(), nullptr);
    return dims;
}

// Read a hyperslab of a dataset into a flat row-major vector.
template <typename T>
std::vector<T> read_slab(hid_t file, const std::string& name, hid_t mem_type,
                         const std::vector<hsize_t>& start, const std::vector<hsize_t>& count)
{
    H5Handle dset(H5Dopen2(file, name.c_str(), H5P_DEFAULT), name.c_str());
    H5Handle fspace(H5Dget_space(dset.get()), "dataspace");
    if (H5Sselect_hyperslab(fspace.get(), H5S_SELECT_SET, start.data(), nullptr,
                            count.data(), nullptr) < 0)
        throw std::runtime_error("Invalid hyperslab for " + name);

    H5Handle mspace(H5Screate_simple(static_cast<int>(count.size()), count.data(), nullptr),
                    "memory dataspace");
    std::size_t n = 1;
    for (hsize_t c : count) n *= c;

    std::vector<T> out(n);
    if (n > 0 && H5Dread(dset.get(), mem_type, mspace.get(), fspace.get(), H5P_DEFAULT,
                         out.data()) < 0)
        throw std::runtime_error("HDF5 read failed for " + name);
    return out;
}

// Number of objects of a given dimension in space[0] (AOS_SHAPE of objects_per_dimension).
hsize_t n_objects(hid_t file, int dimension)
{
    // object[]&AOS_SHAPE dims: ggd, grid, space, objects_per_dimension, 1
    return read_slab<int32_t>(file, kObj + "AOS_SHAPE", H5T_NATIVE_INT32,
                              {0, 0, 0, static_cast<hsize_t>(dimension), 0},
                              {1, 1, 1, 1, 1})[0];
}

// Fill vtkPoints from grid_ggd/space[0]/objects_per_dimension[0] (the nodes).
// Assume wall geometry is X, Y, Z (as in wall-cpp-imas).
void fill_vtk_points(hid_t file, vtkPoints* points)
{
    const hsize_t n = n_objects(file, 0);
    std::cout << "INFO: Reading " << n
              << " points from grid_ggd/space[0]/objects_per_dimension[0]\n";

    const auto dims = dataset_shape(file, kObj + "geometry");
    const hsize_t ncols = dims[5];
    if (ncols < 3) throw std::runtime_error("Invalid geometry size!");

    const auto geom = read_slab<double>(file, kObj + "geometry", H5T_NATIVE_DOUBLE,
                                        {0, 0, 0, 0, 0, 0}, {1, 1, 1, 1, n, ncols});

    points->SetDataTypeToFloat();
    points->SetNumberOfPoints(static_cast<vtkIdType>(n));
    for (hsize_t i = 0; i < n; ++i) {
        points->SetPoint(static_cast<vtkIdType>(i), geom[i * ncols + 0],
                         geom[i * ncols + 1], geom[i * ncols + 2]);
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
void fill_unstructured_grid(hid_t file, vtkPoints* points, vtkUnstructuredGrid* grid)
{
    grid->SetPoints(points);

    const int dimensions[] = {2, 3};
    hsize_t total_cells = 0;
    for (int d : dimensions) total_cells += n_objects(file, d);
    grid->Allocate(static_cast<vtkIdType>(total_cells));

    const auto nodes_dims = dataset_shape(file, kObj + "nodes");
    const hsize_t max_cols = nodes_dims[5];

    std::vector<vtkIdType> pt_ids;
    for (int d : dimensions) {
        const hsize_t n = n_objects(file, d);
        if (n == 0) continue;
        std::cout << "INFO: Reading " << n
                  << " elements from space[0]/objects_per_dimension[" << d << "]\n";

        // Number of nodes per object (nodes_SHAPE), and the node indices (1-based).
        const auto npts_per_obj = read_slab<int32_t>(
            file, kObj + "nodes_SHAPE", H5T_NATIVE_INT32, {0, 0, 0, static_cast<hsize_t>(d), 0, 0},
            {1, 1, 1, 1, n, 1});
        const auto nodes = read_slab<int32_t>(file, kObj + "nodes", H5T_NATIVE_INT32,
                                              {0, 0, 0, static_cast<hsize_t>(d), 0, 0},
                                              {1, 1, 1, 1, n, max_cols});

        for (hsize_t i = 0; i < n; ++i) {
            const int npts = npts_per_obj[i];
            if (npts < 0 || static_cast<hsize_t>(npts) > max_cols)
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
    std::string path = argv[argc - 2];
    const std::string outfile = argv[argc - 1];
    if (!path.empty() && path.back() != '/') path += '/';

    log_stamp("Starting main");

    const std::string h5file = path + "wall.h5";
    H5Handle file(H5Fopen(h5file.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), h5file.c_str());
    log_stamp("Wall HDF5 file opened");

    try {
        vtkNew<vtkPoints> points;
        fill_vtk_points(file.get(), points);
        log_stamp("VTK points created");

        vtkNew<vtkUnstructuredGrid> grid;
        fill_unstructured_grid(file.get(), points, grid);
        log_stamp("VTK unstructured grid created");

        write_binary_vtu(grid, outfile);
        log_stamp("VTU file written");
    } catch (const std::exception& e) {
        std::cerr << "ERROR: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
