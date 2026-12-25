"""Run in 消融实验 to export one or all matrices as labeled CSV."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
for f in map(Path,sys.argv[1:] or sorted(Path('matrices').glob('*.npz'))):
    with np.load(f) as z:
        pd.DataFrame(z['prediction'],index=z['genes'],columns=z['cells']).to_csv(f.with_suffix('.csv'))
