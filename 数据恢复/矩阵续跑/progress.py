import csv,collections
from pathlib import Path
base=Path('../myq22/数据恢复')
with open(base/'矩阵清单.csv',encoding='utf-8-sig') as h: rows=list(csv.DictReader(h))
assert len(rows)==540
done=[r for r in rows if r['状态']=='已归档']
assert all((base/r['路径']).is_file() for r in done)
assert len({r['路径'] for r in done})==len(done)
s=['# 插补矩阵归档进度','',f'已归档 {len(done)} / 540 份矩阵。'+('全部完成。' if len(done)==540 else '未归档的组合不计入本轮结果。'),'','[分组指标](直接输入汇总.xlsx) · [矩阵清单](矩阵清单.csv) · [口径说明](直接输入说明.md)','','| 方法 | 10% | 20% | 30% | 40% | 合计 |','|---|---:|---:|---:|---:|---:|']
for m in dict.fromkeys(r['方法'] for r in rows):
 c=collections.Counter(r['遮蔽率'] for r in done if r['方法']==m)
 s.append('| '+m+' | '+' | '.join(str(c[p])+'/9' for p in ('10%','20%','30%','40%'))+f' | {sum(c.values())}/36 |')
s+=['','## 按数据集浏览','']
for n in sorted({r['数据集'] for r in rows}):
 k=sum(r['数据集']==n for r in done)
 s.append(f'- [{n}]({n}/)  {k}/60')
(base/'归档进度.md').write_text('\n'.join(s)+'\n')
