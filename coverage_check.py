"""Run next to recompute.py under the same Python and input directory."""
import numpy as np,pandas as pd
from pathlib import Path
from scipy.stats import fisher_exact,false_discovery_control,spearmanr
def rd(k,**kw):return pd.read_csv('input/'+k+'.tsv',sep='\t',keep_default_na=False,quoting=3,**kw)
m=rd('mouse',index_col=0);h=rd('long',index_col=0)
p=m.index.intersection(h.index)
g=rd('S7_genes').id
assert len(p)==8020 and len(g)==4377 and set(g)<=set(p)
genes=rd('human_map',header=None)
genes=genes[genes[2]=='protein_coding']
md=rd('modules')
result=[]
for rule in ['first','unique_in_primary']:
 v=genes.drop_duplicates(1) if rule=='first' else genes[genes[0].isin(p)].drop_duplicates(1,keep=False)
 for module,items in md.groupby('module',sort=False):
  a=p.intersection(v.loc[v[1].isin(items.symbol),0]);b=a.intersection(g)
  i,j=len(a),len(b)
  odds,pv=fisher_exact([[j,i-j],[len(g)-j,len(p)-len(g)-i+j]])
  result.append([rule,module,i,j,j/i,odds,pv])
tab=pd.DataFrame(result,columns=['rule','module','eligible','retained','fraction','odds_ratio','p'])
tab['q']=tab.groupby('rule').p.transform(lambda x:false_discovery_control(x.to_numpy()))
out=Path('output');out.mkdir(exist_ok=True)
tab.to_csv(out/'S13_coverage.tsv',sep='\t',index=False)
print(tab.loc[tab.q<.05,['rule','module','eligible','retained','q']])
a=rd('annotation',index_col=0)
def means(x,pat):
 t=a.loc[x.columns,'title'];return x.loc[:,t.str.contains(pat)].mean(axis=1)
u=means(m,'^Young.* Unloading Group$')
x=means(m,'^Young.* Control Group$')-u;y=means(m,'^Young.* Reloading Group$')-u
z=means(h,',Recovery,')-means(h,',Atrophy,')
sets=[('primary',p),('intersection',g),('omitted',p.difference(g))]
res=[]
for k,i in sets:
 f=spearmanr(x.loc[i],z.loc[i]).statistic;t=spearmanr(y.loc[i],z.loc[i]).statistic
 res.append([k,len(i),f,t,t-f])
df=pd.DataFrame(res,columns=['genes','n','reversal','reloading','delta'])
df.to_csv(out/'S14_omitted.tsv',sep='\t',index=False)
print(df)
