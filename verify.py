import pandas as pd
from pathlib import Path

def source(i):
 return pd.read_csv(next(Path('results').glob(f'S{i}_*.tsv')),sep='\t')
for i in [1,2,3,*range(7,19)]:
 k={7:'genes',8:'modules_original',9:'target_differences',11:'modules_alternative',12:'original_sets_bootstrap',15:'extvet',16:'extvet_sensitivity',17:'extvet_histo',18:'extvet_alltraits'}.get(i)
 f=next(Path('output').glob(f'S{i}_*.tsv')) if not k else Path('output' if i<=14 else 'rabbit/results')/(k+'.tsv')
 x=source(i);y=pd.read_csv(f,sep='\t')
 pd.testing.assert_frame_equal(x[y.columns],y,check_dtype=False,rtol=1e-9,atol=1e-10)
 print(i,len(y),len(y.columns))
for i,name in enumerate(['rodent_targets','rabbit','shared'],4):
 pd.testing.assert_frame_equal(source(i),pd.read_csv(f'input/S{i}_{name}.tsv',sep='\t'))
print('S4-S6 references identical. See recompute.py for independent point estimates.')
