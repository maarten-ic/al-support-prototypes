import logging
import sys
import time

print(time.time_ns(), "START script", sys.argv)


from h5py_imas_reader import H5pyDBEntry
from read_geom_h5py import (
    convert_grid_subset_geometry_to_unstructured_grid,
    fill_vtk_points,
)
from vtk import (
    vtkCompositeDataSet,
    vtkPartitionedDataSetCollection,
    vtkPoints,
    vtkXMLPartitionedDataSetCollectionWriter,
)
from vtkmodules.numpy_interface.dataset_adapter import numpyTovtkDataArray


def write_binary_vtpc(grid: vtkPartitionedDataSetCollection, filename: str) -> None:
    """Write the vtkUnstructuredGrid to a binary .vtu file (readable in ParaView)."""
    writer = vtkXMLPartitionedDataSetCollectionWriter()
    writer.SetFileName(filename)
    writer.SetInputData(grid)
    writer.SetDataModeToBinary()
    writer.Write()


def main():
    print(time.time_ns(), "Starting main")
    logging.basicConfig(level="INFO")

    path, outfile = sys.argv[-2:]
    imas_entry = H5pyDBEntry(path, "r")

    ep = imas_entry.get("edge_profiles")
    print(time.time_ns(), "Edge profiles group opened")
    time_idx = 0

    # Extract grid and data of the first time slice
    grid_ggd = ep.grid_ggd[time_idx]
    points = vtkPoints()
    fill_vtk_points(grid_ggd, 0, points, "edge_profiles")
    print(time.time_ns(), "VTK points created")

    # Load grid subsets
    grids = {}
    num_subsets = len(grid_ggd.grid_subset)
    for subset_idx in range(num_subsets):
        grids[subset_idx] = convert_grid_subset_geometry_to_unstructured_grid(
            grid_ggd, subset_idx, points
        )
    print(time.time_ns(), "VTK unstructured grids created")

    # Load electron temperature for each grid subset
    electron_temperature = ep.ggd[time_idx].electrons.temperature
    te_values = electron_temperature[:].values.value
    te_sizes = electron_temperature[:].values.shape[:, 0]
    output = vtkPartitionedDataSetCollection()
    output.SetNumberOfPartitionedDataSets(num_subsets)
    for subset_idx in range(num_subsets):
        subset = grid_ggd.grid_subset[subset_idx]
        grid = grids[subset_idx]
        label = subset.identifier.name.value.decode().replace(" ", "_")
        output.SetPartition(subset_idx, 0, grid)
        output.GetMetaData(subset_idx).Set(vtkCompositeDataSet.NAME(), label)

        num_values = te_sizes[subset_idx]
        values = te_values[subset_idx, :num_values]
        vtk_values = numpyTovtkDataArray(values, "electron temperature")
        assert len(values) == grid.GetNumberOfCells()
        grid.GetCellData().AddArray(vtk_values)

    print(time.time_ns(), "Electron temperature read")
    write_binary_vtpc(output, outfile)
    print(time.time_ns(), "VTU file written")


main()
