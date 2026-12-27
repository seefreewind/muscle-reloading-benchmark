"""Run from the extracted audit directory. Requires Python 3.10+, numpy, scipy and pandas."""
from pathlib import Path
from itertools import combinations
import numpy as np,pandas as pd,scipy
from scipy.stats import rankdata,ttest_ind,ttest_1samp
import sys
out=Path('output');out.mkdir(exist_ok=True)
def read(k,**kw):return pd.read_csv('input/'+k+'.tsv',sep='\t',keep_default_na=False,quoting=3,**kw)
def save(x,k):x.to_csv(out/(k+'.tsv'),index=False,sep='\t')
def table(k):return read(k,index_col=0)
print(sys.version.split()[0],np.__version__,pd.__version__,scipy.__version__)
ann=table('annotation')
assert ann.index.is_unique
s={k:table(k) for k in ['mouse','long','early','short','rat','rabbit']}
for k,x in s.items():
 assert x.index.is_unique and x.columns.is_unique and np.isfinite(x.values).all()
 assert list(ann.loc[x.columns,'series'].unique())==[dict(mouse=102284,long=310344,early=21496,short=237099,rat=310849,rabbit=221331)[k]]
hm=read('human_map',header=None);hm=hm[hm[2]=='protein_coding']
rm=read('rabbit_map',header=None)[[0,1,2]].drop_duplicates()
rm=rm[(rm[1]!='')&~rm[1].duplicated(keep=False)&(rm[2]=='protein_coding')]
o=read('ocuniculus_map',header=None)
o=o[(o[4]=='ortholog_one2one')&o[0].isin(hm[0])]
links=rm.set_index(1)[0].map(o.set_index(2)[0]).dropna()
s['rabbit']=s['rabbit'].loc[s['rabbit'].index.intersection(links.index)].rename(index=links)
assert s['rabbit'].index.is_unique
d={}
for pref,k in [('Young','adult'),('Old','old')]:
 x=s['mouse'];t=ann.loc[x.columns,'title']
 d[k]=[x.loc[:,t.str.startswith(pref)&t.str.endswith(desc)] for desc in [' Control Group',' Unloading Group',' Reloading Group']]
for k in ['long','early']:
 x=s[k];t=ann.loc[x.columns,'title']
 keys=t.str.split(',').str[2] if k=='long' else t.str.split('-').str[0]
 d[k]=[]
 for term in (['Baseline','Atrophy','Recovery'] if k=='long' else ['Unloading_0h','Unloading_48h','Reloading_24h']):
  sel=t.str.split(',').str[1].eq(term) if k=='long' else t.str.endswith(term)
  q=x.loc[:,sel].rename(columns=keys).sort_index(axis=1)
  assert q.columns.is_unique
  d[k].append(q)
 assert d[k][0].columns.equals(d[k][1].columns) and d[k][1].columns.equals(d[k][2].columns)
x=s['rat'];t=ann.loc[x.columns];d['rat']=[]
for cond in ['sham','TTX','TTX+Recovery']:
 l=t.loc[t.condition==cond,'title'].tolist()
 assert all(a.endswith('_L') for a in l)
 y=x.rename(columns=t.title)
 d['rat'].append(pd.DataFrame({a:y[a]-y[a[:-1]+'R'] for a in l}))
for k,terms in [('short',['control','unloading','reloading']),('rabbit',['injury only','repair only'])]:
 x=s[k];t=ann.loc[x.columns,'title']
 d[k]=[x.loc[:,t.str.contains(a)] for a in terms]
for k,n in dict(adult=[9,4,4],old=[9,6,4],short=[4,2,3],long=[9]*3,early=[7]*3,rat=[3]*3,rabbit=[4,5]).items():
 assert [a.shape[1] for a in d[k]]==n,k
 assert sum(n)==len(set(u for a in d[k] for u in a.columns)) or k in ['long','early']
print('Membership and pairing checks passed')
def intersect(*names):return sorted(set.intersection(*(set(d[k][0].index) for k in names)))
g=intersect(*d);p=intersect('adult','long');ep=intersect('adult','long','early')
assert [len(p),len(ep),len(g)]==[8020,7180,4377]
targets=['long','early','old','short','rat','rabbit']
def get(k,g):return [a.loc[g].to_numpy().T.copy() for a in d[k]]
def rank(x):
 r=rankdata(x,axis=-1);r-=r.mean(axis=-1,keepdims=True)
 return r/np.linalg.norm(r,axis=-1,keepdims=True)
def calc(x,y):
 c,u,r=x;v=rank(np.stack([c.mean(0)-u.mean(0),r.mean(0)-u.mean(0)]))
 a,b=v@rank(y[-1].mean(0)-y[-2].mean(0))
 return a,b,b-a
results=[]
for label,gs,ts in [('primary',p,['long']),('early',ep,['early']),('rabbit',intersect('adult','rabbit'),['rabbit']),('rodent',intersect('adult','old','rat','short'),['old','short','rat']),('common',g,targets)]:
 for k in ts:results.append([label,k,len(gs),*calc(get('adult',gs),get(k,gs))])
df=pd.DataFrame(results,columns=['set','target','n','M1','M2','delta'])
save(df,'estimates');print(df)
q=intersect('adult','rabbit');x=get('adult',q);y=get('rabbit',q)
allr=np.vstack(y);obs=calc(x,y)[2];perms=[]
for combo in combinations(range(9),5):
 i=np.isin(np.arange(9),combo);perms.append(calc(x,[allr[~i],allr[i]])[2])
assert sum(abs(np.array(perms))>=abs(obs)-1e-12)==26
groups=['adult','long','rat','rabbit']
def joint(z):
 z=np.array(z);p=np.minimum(1,2*np.minimum(z.max(0),1-z.min(0)))
 return p
md=read('modules');modnames=md.module.unique()
symbols=hm.set_index(0).loc[g,1].values
mask=np.array([np.isin(symbols,md.loc[md.module==m,'symbol']) for m in modnames])
for mode in ['genes','modules']:
 res=pd.DataFrame({'id':g} if mode=='genes' else {'module':modnames,'n':mask.sum(1)})
 ps=[]
 for k in groups:
  u,r=get(k,g)[-2:]
  if mode=='modules':u,r=[np.column_stack([x[:,i].mean(1) for i in mask]) for x in [u,r]]
  res[k]=r.mean(0)-u.mean(0)
  test=ttest_1samp(r-u,0,alternative='greater') if k=='long' else ttest_ind(r,u,equal_var=False,alternative='greater')
  ps.append(test.pvalue)
 res['p_joint']=joint(ps)
 if mode=='modules':res.loc[res.n<30,'p_joint']=np.nan
 res['q_joint']=scipy.stats.false_discovery_control(res.p_joint.fillna(1))
 res.loc[res.p_joint.isna(),'q_joint']=np.nan
 save(res,mode if mode=='genes' else 'modules_alternative')
 print(mode,'min P',res.p_joint.min(),'min q',res.q_joint.min())
# Contrast each target's delta with the later human delta using one shared source resample.
raw={k:get(k,g) for k in ['adult']+targets}
rng=np.random.default_rng(20261227)
def weights(n,b):return rng.multinomial(n,np.repeat(1/n,n),size=b)/n
def sample(b):
 def diff(k):
  u,r=raw[k][-2:]
  if k in ['long','early']:return weights(len(u),b)@(r-u)
  return weights(len(r),b)@r-weights(len(u),b)@u
 c,u,r=raw['adult']
 v=weights(len(u),b)@u
 w=rank(weights(len(r),b)@r-v)-rank(weights(len(c),b)@c-v)
 return np.stack([(w*rank(diff(k))).sum(1) for k in targets],1)
bt=np.concatenate([sample(50) for _ in range(100)])
assert np.isfinite(bt).all()
m=df.loc[df['set']=='common','delta'].values
a=bt[:,1:]-bt[:,[0]]
z=pd.DataFrame(dict(target=targets[1:],difference=m[1:]-m[0],lo99=np.quantile(a,.005,axis=0),hi99=np.quantile(a,.995,axis=0)))
save(z,'target_differences');print(z)
save(pd.DataFrame(dict(target=targets,delta=m,lo=np.quantile(bt,.025,axis=0),hi=np.quantile(bt,.975,axis=0))),'bootstrap')
ref=table('benchmark')
tol=1e-10
for row in df.itertuples():
 if row.set in ['primary','early']:
  pre='rep_' if row.set=='early' else ''
  expected=ref.loc[[pre+x for x in ['M1','M2','delta']],'estimate'].values
 if row.set=='common':expected=table('S6_shared').loc[row.target,['M1','M2','delta']].values
 if row.set=='rabbit':expected=table('S5_rabbit')['estimate'].values
 if row.set=='rodent':
  rr=read('S4_rodent_targets');expected=rr.loc[rr.target==row.target,'estimate'].values
 np.testing.assert_allclose([row.M1,row.M2,row.delta],expected,rtol=0,atol=tol)
assert (pd.Series(symbols).duplicated(keep=False)&pd.Series(symbols).isin(md.symbol)).sum()==0
res2=table('S8_modules')
frozen=hm.drop_duplicates(1).set_index(1)[0]
original=np.array([np.isin(g,md.loc[md.module==m,'symbol'].map(frozen)) for m in modnames])
assert np.array_equal(original.sum(1),res2.n)
pp=[];origout=res2[['n']].copy()
for k in groups:
 u,r=get(k,g)[-2:]
 u,r=[np.column_stack([x[:,i].mean(1) for i in original]) for x in [u,r]]
 origout[k]=r.mean(0)-u.mean(0)
 np.testing.assert_allclose(r.mean(0)-u.mean(0),res2[k],rtol=0,atol=tol)
 pp.append((ttest_1samp(r-u,0,alternative='greater') if k=='long' else ttest_ind(r,u,equal_var=False,alternative='greater')).pvalue)
j=joint(pp)
np.testing.assert_allclose(j[res2.n>=30],res2.loc[res2.n>=30,'p_joint'].astype(float),atol=tol,rtol=0)
origout['p_joint']=np.where(res2.n>=30,j,np.nan)
origout['q_joint']=scipy.stats.false_discovery_control(origout.p_joint.fillna(1))
origout.loc[res2.n<30,'q_joint']=np.nan
save(origout.reset_index(),'modules_original')
assert np.array_equal(np.sign(origout[groups].values),np.sign(res[groups].values))
chk=pd.read_csv(out/'genes.tsv',sep='\t',index_col=0).loc[g]
ref7=table('S7_genes').loc[g]
for k in groups+['p_joint','q_joint']:np.testing.assert_allclose(chk[k],ref7[k],rtol=0,atol=tol)
print('PASS: 12 estimates, sample groups, 4377 genes, frozen modules, 126 rabbit allocations')
# Additional direct resampling of the primary and early targets on their original gene sets.
def pairboot(k,gs,seed):
 c,u,r=get('adult',gs);a,b=get(k,gs)[-2:]
 rnd=np.random.default_rng(seed)
 def draw(x):
  n=len(x);return rnd.multinomial(n,np.ones(n)/n,size=40)@x/n
 ans=[]
 for _ in range(125):
  source=draw(u)
  y=rank(draw(b-a))
  m1=(rank(draw(c)-source)*y).sum(1)
  m2=(rank(draw(r)-source)*y).sum(1)
  ans.extend(m2-m1)
 return np.quantile(ans,[.025,.975])
vals=[]
for k,gs,seed in [('long',p,49819),('early',ep,49820)]:
 lo,hi=pairboot(k,gs,seed)
 assert (lo<0 and hi<0) if k=='long' else (lo<0 and hi>0)
 vals.append([k,len(gs),seed,lo,hi])
save(pd.DataFrame(vals,columns=['cohort','n_genes','seed','lo95','hi95']),'original_sets_bootstrap')
print('Original-set percentile checks',vals)
