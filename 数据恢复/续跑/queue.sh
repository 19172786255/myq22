set -eu
export HOME=$PWD OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 TF_USE_LEGACY_KERAS=1 TF_NUM_INTRAOP_THREADS=1 TF_NUM_INTEROP_THREADS=1 PYTHONHASHSEED=42
mkdir -p logs pred
exe=python
if [[ "$1" == AGImpute || "$1" == DeepImpute ]];then exe=py/bin/python;fi
awk -F, -v m="$1" '$2==m && $4!="已完成"{sub(/%/,"",$3);print $1,$3}' ../myq22/数据恢复/指标明细.csv |while read n p;do
 id=${1}_${n}_$p
 test -f "pred/$id.npy" && continue
 "$exe" -u resume.py "$1" "$n" "$p" >"logs/$id" 2>&1 </dev/null || echo "failed $id"
done
