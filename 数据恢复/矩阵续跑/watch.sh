set -eu
cd /workspace/recovery
exec 9>archive.lock
flock -n 9
while :; do
 bash code/publish.sh || { echo 'Publication failed; check Git status and logs'; exit 1; }
 n=$(grep -c 已归档 ../myq22/数据恢复/矩阵清单.csv)
 if [[ $n == 540 ]];then date -u >complete;break;fi
 for delay in {1..10};do
  if python - <<'PY'
import csv,pathlib,sys
with open('../myq22/数据恢复/矩阵清单.csv',encoding='utf-8-sig') as f:
 pending=any(r['状态']!='已归档' and pathlib.Path("pred",r['方法']+'_'+r['数据集']+'_'+r['遮蔽率'][:-1]+'.npy').exists() for r in csv.DictReader(f))
sys.exit(0 if pending else 1)
PY
  then break;fi
  sleep 30
 done
done
