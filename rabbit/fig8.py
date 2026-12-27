from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd,numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyBboxPatch
v=Path('veterinary/TVJ_final_review')
navy='#18354b';teal='#00796d';orange='#ba521a'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#aebec7','axes.labelcolor':navy,'text.color':navy,'xtick.color':navy,'ytick.color':navy,'axes.unicode_minus':True})
fig=plt.figure(figsize=(12,8.3))
def panel(x,y,name):
 fig.text(x,y,name[:1],fontsize=17,weight='bold',color=navy);fig.text(x+.033,y+.002,name[2:],fontsize=13,weight='bold')
panel(.025,.95,'A Paired shoulders after tendon repair')
panel(.525,.95,'B Difference in ranking correlations')
panel(.025,.49,'C Associations adjusted for week')
panel(.525,.49,'D Fat and relative ranking agreement')
a=fig.add_axes([.03,.59,.433,.304]);a.axis('off');a.set(xlim=(0,1),ylim=(0,1))
a.text(.5,.92,'Tendon release → 8 weeks → repair',ha='center',weight='bold')
a.plot([.12,.88],[.68,.68],lw=2,color='#b8ccd5')
colors=['#3463a1','#07816b','#bc591f','#804481']
for i,(wk,n,c) in enumerate(zip([1,2,4,8],[4,5,4,4],colors)):
 x=.12+i*.253
 a.scatter(x,.68,s=1350,color=c,zorder=3)
 a.text(x,.68,str(wk),ha='center',va='center',color='white',weight='bold',size=14)
 a.text(x,.49,'n = '+str(n),ha='center')
a.text(.5,.33,'Weeks after repair  ·  17 rabbits in four groups',ha='center')
a.add_patch(FancyBboxPatch((.025,.01),.95,.2,boxstyle='round,pad=.012',facecolor='#ebf4f4',edgecolor='none'))
a.text(.5,.112,'Repaired and contralateral muscle from each rabbit',ha='center',va='center',size=10.6)
b=fig.add_axes([.65,.65,.313,.236])
d=pd.read_csv('results/extvet.tsv',sep='\t').query("metric=='difference'")
b.axvline(0,ls='--',color='#85949f')
for i,row in enumerate(d.itertuples()):
 b.plot([row.lower,row.upper],[1-i]*2,color=teal,lw=2.4)
 b.scatter(row.estimate,1-i,color=teal,s=70,zorder=4)
 b.text(row.estimate,1-i+.20,f'{row.estimate:.3f}'.replace('-','−'),ha='center',weight='bold')
b.set(yticks=[1,0],yticklabels=['8 vs 1 wk','4 vs 2 wk'],xlim=(-.34,.12),ylim=(-.44,1.55),xlabel='Δρ   (reloading − reversal)')
b.spines['left'].set_visible(False);b.tick_params(axis='y',length=0)
c=fig.add_axes([.13,.122,.333,.30])
t=pd.read_csv('results/extvet_histo.tsv',sep='\t')
ar=t.pivot(index='trait',columns='score',values='partial').loc[['CSA','Fibrosis','Fat','Degen'],['M1','M2','delta']].values
im=c.imshow(ar,cmap=LinearSegmentedColormap.from_list('heat',[orange,'#fafafa',teal]),vmin=-.75,vmax=.75,aspect='auto')
c.set(xticks=range(3),xticklabels=['Reversal','Reloading','Difference'],yticks=range(4),yticklabels=['Fibre area','Fibrosis','Fat','Degeneration'])
c.tick_params(length=0,pad=7)
for i,j in np.ndindex(ar.shape):c.text(j,i,f'{ar[i,j]:.3f}'.replace('-','−'),ha='center',va='center',color='white' if abs(ar[i,j])>.43 else navy)
fig.colorbar(im,cax=fig.add_axes([.15,.05,.29,.012]),orientation='horizontal',ticks=[-.75,0,.75])
z=fig.add_axes([.62,.105,.347,.293]);r=pd.read_csv('tmp/extvet/paired.tsv',sep='\t')
for k in ['Fat','delta']:
 q=r[k].rank();r[k]=q-q.groupby(r.week).transform('mean')
assert abs(r.Fat.corr(r.delta)-ar[2,2])<1e-10
for (w,g),col,mark in zip(r.groupby('week'),colors,['o','s','^','D']):z.scatter(g.Fat,g.delta,s=108 if w==1 else 40,facecolors='none' if w==1 else col,label=f'{w} wk',marker=mark,edgecolor=col if w==1 else 'white',linewidth=1.5 if w==1 else .45,zorder=4 if w==1 else 3)
for fn in [z.axvline,z.axhline]:fn(0,color='#c8d6dc',lw=1)
z.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=4,frameon=False,fontsize=10,columnspacing=.8,handletextpad=.2)
z.set(xlabel='Fat difference (adjusted rank)',ylabel='Δρ (adjusted rank)')
fig.savefig(v/'source/figures/Fig8.png',dpi=360)
fig.savefig(v/'Fig8.svg')
fig.savefig('tmp/terminal/check.png',dpi=78)
