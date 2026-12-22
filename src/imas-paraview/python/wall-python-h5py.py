import logging
import sys
import time

print(time.time_ns(), "START script", sys.argv)

from h5py_imas_reader import H5pyDBEntry
from read_geom_h5py import (
    convert_grid_subset_geometry_to_unstructured_grid,
    fill_vtk_points,
)
from vtk import vtkPoints, vtkUnstructuredGrid, vtkXMLUnstructuredGridWriter


def write_binary_vtu(grid: vtkUnstructuredGrid, filename: str) -> None:
    """Write the vtkUnstructuredGrid to a binary .vtu file (readable in ParaView)."""
    writer = vtkXMLUnstructuredGridWriter()
    writer.SetFileName(filename)
    writer.SetInputData(grid)
    writer.SetDataModeToBinary()
    writer.Write()


def main():
    print(time.time_ns(), "Starting main")
    logging.basicConfig(level="INFO")

    path, outfile = sys.argv[-2:]
    entry = H5pyDBEntry(path, "r")
    wall = entry.get("wall")
    print(time.time_ns(), "Wall HDF5 group opened")

    grid_ggd = wall.description_ggd[0].grid_ggd[0]
    points = vtkPoints()
    fill_vtk_points(grid_ggd, 0, points, "wall")
    print(time.time_ns(), "VTK points created")
    grid = convert_grid_subset_geometry_to_unstructured_grid(grid_ggd, -1, points)
    print(time.time_ns(), "VTK unstructured grid created")

    write_binary_vtu(grid, outfile)
    print(time.time_ns(), "VTU file written")


main()
