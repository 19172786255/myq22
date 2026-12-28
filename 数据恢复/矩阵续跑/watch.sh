set -eu
cd /workspace/recovery
while :; do
 bash code/publish.sh || exit 1
 n=$(grep -c 已归档 ../myq22/数据恢复/矩阵清单.csv)
 if [[ $n == 540 ]];then date -u >complete;break;fi
 sleep 300
done
