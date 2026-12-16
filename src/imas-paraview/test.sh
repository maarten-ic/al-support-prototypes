mkdir -p tmp

# Low resolution wall IDS:
/usr/bin/time -v python wall-python-imas.py /work/imas/shared/imasdb/ITER_MD/3/116100/1001/ tmp/wall-lr-imas.vtu
/usr/bin/time -v python wall-python-h5py.py /work/imas/shared/imasdb/ITER_MD/3/116100/1001/ tmp/wall-lr-h5py.vtu
# High resolution wall IDS:
/usr/bin/time -v python wall-python-imas.py /work/imas/shared/imasdb/ITER_MD/3/116100/3001/ tmp/wall-hr-imas.vtu
/usr/bin/time -v python wall-python-h5py.py /work/imas/shared/imasdb/ITER_MD/3/116100/3001/ tmp/wall-hr-h5py.vtu
