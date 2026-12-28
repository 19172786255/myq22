"""python read.py file.npz [output.csv]"""
import pandas as pd,numpy as np,sys
from pathlib import Path
f=Path(sys.argv[1])
with np.load(f,allow_pickle=False) as z:
 a=pd.DataFrame(z['prediction'],index=z['genes'],columns=z['cells'])
a.to_csv(sys.argv[2] if len(sys.argv)>2 else f.with_suffix('.csv'))
