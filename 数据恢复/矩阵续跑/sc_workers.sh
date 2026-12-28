#!/bin/bash
# Start one scImpute worker for each finished queue, up to three.
set -eu
cd /workspace/recovery
mkdir -p logs locks pred
export HOME=$PWD OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONHASHSEED=42
worker(){
 local n p id
 for n in $1;do
  for p in 10 20 30 40;do
   id=scImpute_${n}_$p
   if [[ "$id" == "scImpute_Klein_10" ]] && pgrep -f '^python -u resume.py scImpute Klein 10$' >/dev/null;then continue;fi
   if test -f pred/$id.npy || test -f "../myq22/数据恢复/$n/插补矩阵/$p%/scImpute.npz";then continue;fi
   while [[ $(awk '$1=="anon"{print $2}' /sys/fs/cgroup/memory.stat) -gt 22548578304 ]];do sleep 60;done
   py/bin/python -u code/resume.py scImpute "$n" "$p" >logs/worker.$id.$BASHPID 2>&1 || echo "failed $id"
  done
 done
}
exec 8>locks/sc_workers
flock -n 8
initial=$#
started=0
orders=('Dataset1 Mixture NB ZINB Type Time Kolodziejczyk Zeisel Klein' 'Zeisel Klein Kolodziejczyk Time Type ZINB NB Mixture Dataset1' 'Time Kolodziejczyk Type ZINB NB Mixture Dataset1 Klein Zeisel')
while ((started < 3 && started < initial));do
 finished=0
 for pid in "$@";do
  if ! kill -0 "$pid" 2>/dev/null;then finished=$((finished+1));fi
 done
 if ((finished>started));then
  worker "${orders[$started]}" &
  started=$((started+1))
 else sleep 45;fi
done
wait
