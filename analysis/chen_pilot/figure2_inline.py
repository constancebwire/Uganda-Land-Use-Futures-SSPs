"""Reproduce the revised four-panel national trajectories."""
from pathlib import Path
import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).parent
a=pd.read_csv(R/'Chen_stocks.csv')
g=pd.read_csv(R.parent/'all_five_update/Gao_All_SSP_stocks.csv')
sc=['SSP1_RCP26','SSP2_RCP45','SSP3_RCP70','SSP4_RCP60','SSP5_RCP85']
labs=['SSP1–2.6','SSP2–4.5','SSP3–7.0','SSP4–6.0','SSP5–8.5']
colors=['#26846d','#327ba4','#a56a9e','#bc9439','#b3423f']
markers=['o','s','^','v','P']
ticks=[2010,2020,2030,2050,2070,2100]
plt.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','ps.fonttype':42,'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,axs=plt.subplots(2,2,figsize=(10,6.6))
for i,cl in enumerate(['Cropland','Forest and shrubland','Grassland and pasture']):
 ax=axs.flat[i]
 q=a[(a.land_class==cl)&(a.subregion=='Uganda')]
 v=q[q.year==2015].area_ha.iloc[0]/1e6
 ax.scatter(2015,v,color='#252525',marker='D',s=30,zorder=6,label='Chen 2015 baseline')
 for s,lab,col,m in zip(sc,labs,colors,markers):
  p=q[q.scenario==s].sort_values('year')
  ax.plot([2015,*p.year],[v,*p.area_ha/1e6],color=col,marker=m,ms=3.0,lw=1.65,label=lab)
 ax.set_title(f'({chr(97+i)}) {cl.replace(" and "," / ")}',loc='left',fontsize=11.4,weight='bold',color='black')
 if i==2:ax.set_ylim(bottom=0)
ax=axs.flat[3]
for i,(c,m) in enumerate(zip(colors,markers),1):
 p=g[(g.scenario==f'SSP{i}')&(g.subregion=='Uganda')].sort_values('year')
 ax.plot(p.year,p.urban_ha/1e6,color=c,marker=m,ms=3.7,lw=1.7)
ax.set_title('(d) Fractional urban land (Gao)',loc='left',fontsize=11.4,weight='bold',color='black')
ax.set_ylim(bottom=0)
for ax in axs.flat:
 ax.set_xlim(2010,2100);ax.set_xticks(ticks);ax.set_xlabel('Year');ax.set_ylabel('Million ha');ax.grid(axis='y',color='#d9d9d9',lw=.6)
 ax.tick_params(labelsize=9)
fig.legend(*axs.flat[0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.50,.033),frameon=False,ncol=3,fontsize=9.0)
fig.subplots_adjust(left=.085,right=.985,top=.96,bottom=.18,wspace=.31,hspace=.48)
out=R/'Fig2_National_trajectories'
for ext in ['png','tiff','svg','eps']:
 fig.savefig(out.with_suffix('.'+ext),dpi=600 if ext=='tiff' else 180,bbox_inches='tight',facecolor='white',**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}))
print('All four panels use 2010/2020/2030/2050/2070/2100; only original available projection markers plotted.')
