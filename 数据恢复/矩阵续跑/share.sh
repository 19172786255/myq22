#!/bin/bash
set -eu
cd /workspace/recovery
export HOME=$PWD OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 TF_USE_LEGACY_KERAS=1 TF_NUM_INTRAOP_THREADS=1 TF_NUM_INTEROP_THREADS=1 PYTHONHASHSEED=42 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1
mkdir -p pred logs locks
for n in Dataset1 Mixture NB ZINB Type Time Kolodziejczyk Klein Zeisel;do
 for p in 10 20 30 40;do
  for m in "$@";do
   id=${m}_${n}_$p
   if test -f pred/$id.npy || test -f "../myq22/数据恢复/$n/插补矩阵/$p%/$m.npz";then continue;fi
   while [ "$(awk '$1=="anon"{print $2}' /sys/fs/cgroup/memory.stat)" -gt 22548578304 ];do sleep 30;done
   echo "$(date -u) $id"
   py/bin/python -u code/resume.py "$m" "$n" "$p" >logs/share.$id.$$ 2>&1 || echo "failed $id"
  done
 done
done
