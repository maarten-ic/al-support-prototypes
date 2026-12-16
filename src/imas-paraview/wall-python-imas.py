import logging
import sys
import time

print(time.time_ns(), "START script", sys.argv)


import imas
from read_geom import convert_grid_subset_geometry_to_unstructured_grid, fill_vtk_points
from vtk import vtkPoints, vtkUnstructuredGrid, vtkXMLUnstructuredGridWriter


def write_binary_vtu(grid: vtkUnstructuredGrid, filename: str) -> None:
    """Write the vtkUnstructuredGrid to a binary .vtu file (readable in ParaView)."""
    writer = vtkXMLUnstructuredGridWriter()
    writer.SetFileName(filename)
    writer.SetInputData(grid)
    # writer.SetDataModeToBinary()
    writer.Write()


def main():
    print(time.time_ns(), "Starting main")
    logging.basicConfig(level="INFO")

    path, outfile = sys.argv[-2:]
    imas_entry = imas.DBEntry("imas:hdf5?path=" + path, "r")

    wall = imas_entry.get("wall", lazy=True, autoconvert=False)
    print(time.time_ns(), "Wall IDS lazy loaded")

    grid_ggd = wall.description_ggd[0].grid_ggd[0]
    points = vtkPoints()
    fill_vtk_points(grid_ggd, 0, points, "wall")
    print(time.time_ns(), "VTK points created")
    grid = convert_grid_subset_geometry_to_unstructured_grid(grid_ggd, -1, points)
    print(time.time_ns(), "VTK unstructured grid created")

    write_binary_vtu(grid, outfile)
    print(time.time_ns(), "VTU file written")

main()
