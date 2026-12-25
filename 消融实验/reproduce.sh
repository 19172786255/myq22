set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p cache logs matrices
seq 1 5 | xargs -P4 -n1 python graphs.py
bash jobs.sh
python evaluate.py
