mkdir -p tmp

# Low resolution wall IDS:
/usr/bin/time -v python python/wall-python-imas.py /work/imas/shared/imasdb/ITER_MD/3/116100/1001/ tmp/wall-lr-python-imas.vtu
/usr/bin/time -v python python/wall-python-h5py.py /work/imas/shared/imasdb/ITER_MD/3/116100/1001/ tmp/wall-lr-python-h5py.vtu
# High resolution wall IDS:
/usr/bin/time -v python/python wall-python-imas.py /work/imas/shared/imasdb/ITER_MD/3/116100/3001/ tmp/wall-hr-python-imas.vtu
/usr/bin/time -v python/python wall-python-h5py.py /work/imas/shared/imasdb/ITER_MD/3/116100/3001/ tmp/wall-hr-python-h5py.vtu
