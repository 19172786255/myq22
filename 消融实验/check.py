from pathlib import Path
import pandas as pd
import numpy as np
expected={f'{m}_{s}' for m in ['A1','A2','A3','A4','A5','A6','A7','Hybrid','NoPrior','Residual'] for s in range(1,6)}
assert {f.stem for f in Path('matrices').glob('*.npz')}==expected
df=pd.read_csv('metrics.csv')
assert len(df)==204
assert df.query("region=='observed'").RMSE.max()==0
assert df.query("region=='all'").PCC.notna().all()
for f in expected:
    if not f.startswith(('A6','Residual')):assert 'epoch=42 ' in Path('logs',f).read_text()
print('Validated 50 matrices and 204 region records')
