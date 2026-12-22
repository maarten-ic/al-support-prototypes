"""Helper classes for reading IMAS data from HDF5 files without using the acces layer."""

from pathlib import Path
from typing import Literal

import h5py


class H5pyDBEntry:
    def __init__(self, imas_entry_path: str | Path, mode: Literal["r"] = "r") -> None:
        if isinstance(imas_entry_path, str):
            imas_entry_path = imas_entry_path.removeprefix("imas:hdf5?path=")

        self.path = Path(imas_entry_path)
        masterfile = self.path / "master.h5"
        if not masterfile.exists():
            raise FileNotFoundError(
                f"Invalid path for IMAS entry '{self.path}': no master.h5 found."
            )
        self.masterfile = h5py.File(masterfile, mode)

    def get(self, ids_name: str, occurrence: int = 0) -> "H5pyIMASHelper":
        groupname = f"{ids_name}_{occurrence}" if occurrence else ids_name
        group = self.masterfile[groupname]  # raises KeyError if non-existing
        return H5pyIMASHelper(group, "", ())


class H5pyIMASHelper:
    """Helper class that (without guarantees!) attempts to be source-compatible with
    IMAS-Python code, but uses direct h5py data access."""

    def __init__(
        self, h5group: h5py.Group, path: str, indices: tuple[int | slice, ...]
    ) -> None:
        self._group = h5group
        self._path = path
        self._indices = indices

    def __getitem__(self, value: int | slice | str) -> "H5pyIMASHelper":
        if isinstance(value, str):
            newpath = value if not self._path else f"{self._path}&{value}"
            return H5pyIMASHelper(self._group, newpath, self._indices)
        return H5pyIMASHelper(
            self._group, self._path + "[]", self._indices + (value,)
        )

    def __getattr__(self, value: str) -> "H5pyIMASHelper":
        return self[value]

    def __len__(self) -> int:
        return int(self.shape[0])

    def __iter__(self):
        for i in range(len(self)):
            yield self[i]

    @property
    def value(self):
        return self._group[self._path][self._indices]

    @property
    def shape(self):
        try:
            # Shape of an Array of Structures
            shape = self._group[self._path + "[]&AOS_SHAPE"]
        except KeyError:
            # Shape of a data variable
            shape = self._group[self._path + "_SHAPE"]
        return shape[self._indices]
