set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for m in A7 A2 A3 A4 A1 A5 Hybrid NoPrior; do
 for s in 1 2 3 4 5; do echo "$m $s"; done
done | xargs -n2 -P4 bash -ec '
m=$1; s=$2
until [ -f cache/${s}_6.pt ]; do sleep 3; done
if ! [ -f cache/${m}_${s}.ckpt ]; then python fit.py "$m" "$s" >logs/${m}_${s} 2>&1; fi
python predict.py "$m" "$s" >>logs/${m}_${s} 2>&1
' _
