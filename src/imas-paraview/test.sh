mkdir -p tmp

# Configure environment for a local IMAS install
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$HOME/.local/lib
export PKG_CONFIG_PATH=$PKG_CONFIG_PATH:$HOME/.local/lib/pkgconfig

# Build C++ programs
cmake -B build cpp
make -C build

# URIs of Wall GGD machine description (low-resolution and high-resolution)
LR_URI=/work/imas/shared/imasdb/ITER_MD/3/116100/1001/
HR_URI=/work/imas/shared/imasdb/ITER_MD/3/116100/3001/
SOLPS_URI=/work/imas/shared/imasdb/ITER_SCENARIOS/4/123364/1

# Low resolution wall IDS:
/usr/bin/time -v python python/wall-python-imas.py $LR_URI tmp/wall-lr-python-imas.vtu
/usr/bin/time -v python python/wall-python-h5py.py $LR_URI tmp/wall-lr-python-h5py.vtu
/usr/bin/time -v build/wall-cpp-imas $LR_URI tmp/wall-lr-cpp-imas.vtu
/usr/bin/time -v build/wall-cpp-hdf5 $LR_URI tmp/wall-lr-cpp-hdf5.vtu

# High resolution wall IDS:
/usr/bin/time -v python python/wall-python-imas.py $HR_URI tmp/wall-hr-python-imas.vtu
/usr/bin/time -v python python/wall-python-h5py.py $HR_URI tmp/wall-hr-python-h5py.vtu
/usr/bin/time -v build/wall-cpp-imas $HR_URI tmp/wall-hr-cpp-imas.vtu
/usr/bin/time -v build/wall-cpp-hdf5 $HR_URI tmp/wall-hr-cpp-hdf5.vtu

# SOLPS edge_profiles IDS:
/usr/bin/time -v python python/solps-python-imas.py $SOLPS_URI tmp/solps-python-imas.vtpc
/usr/bin/time -v python python/solps-python-h5py.py $SOLPS_URI tmp/solps-python-h5py.vtpc
/usr/bin/time -v build/solps-cpp-imas $SOLPS_URI tmp/solps-cpp-imas.vtpc
/usr/bin/time -v build/solps-cpp-hdf5 $SOLPS_URI tmp/solps-cpp-hdf5.vtpc
