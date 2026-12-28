set -eu
cd /workspace/recovery
export OPENBLAS_NUM_THREADS=1
python -B code/archive.py
python -B code/progress.py
cd ../myq22
retry_git() {
 for delay in 10 30 90 300; do
  if git "$@";then return 0;fi
  sleep "$delay"
 done
 git "$@"
}
retry_git fetch origin main
git merge-base --is-ancestor origin/main HEAD
shopt -s nullglob
files=(数据恢复/归档进度.md 数据恢复/矩阵清单.csv 数据恢复/直接输入汇总.xlsx 数据恢复/*/直接输入指标.xlsx 数据恢复/直接输入说明.md 数据恢复/矩阵续跑 数据恢复/*/插补矩阵/*/*.npz)
git -c core.compression=0 add -- "${files[@]}"
if ! git diff --cached --quiet -- "${files[@]}";then
 git commit -m "保存直接输入的插补矩阵与对应指标 $(grep -c 已归档 数据恢复/矩阵清单.csv)/540" -- "${files[@]}"
fi
retry_git -c pack.window=0 -c pack.compression=0 push origin HEAD:main
