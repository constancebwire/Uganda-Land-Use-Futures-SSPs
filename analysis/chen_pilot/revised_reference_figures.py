"""Supplementary wetland and official baseline plots without static water-area bars."""
from pathlib import Path
import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).parent
D=R.parents[1]/'data'
ref=pd.read_csv(D/'Wetland_reference.csv')
wet=pd.read_csv(D/'Chen_cropland_wetland_overlap.csv')
bench=pd.read_csv(D/'Official_2015_baseline_comparison.csv')
sc=['SSP1_RCP26','SSP2_RCP45','SSP3_RCP70','SSP4_RCP60','SSP5_RCP85']
plt.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','ps.fonttype':42,'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
def save(fig,n):
 for ext in ['png','svg','tiff','eps']:
  fig.savefig(R/f'{n}.{ext}',dpi=(600 if ext=='tiff' else 180),bbox_inches='tight',facecolor='white',**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}))
 plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(10,4.2))
p=ref[ref.subregion!='Uganda'].groupby('region').sum(numeric_only=True).reindex(['Central','Eastern','Northern','Western'])/1e6
x=np.arange(4);ax=axs[0]
ax.bar(x-.17,p.dominant_GLWD_ha,.34,label='Dominant reference',color='#a1c8b0')
ax.bar(x+.17,p.majority_GLWD_ha,.34,label='Majority reference',color='#367b65')
ax.set_xticks(x,p.index);ax.set_ylabel('Million ha');ax.set_title('(a) Static wetland reference',loc='left',weight='bold',fontsize=11);ax.grid(axis='y',alpha=.15)
p=wet.query("subregion=='Uganda' and start==2020 and end==2050 and scenario in @sc").set_index('scenario').reindex(sc)
ax=axs[1];x=np.arange(5)
ax.bar(x-.17,p.overlap_dominant_ha/1000,.34,label='Dominant reference',color='#a1c8b0');ax.bar(x+.17,p.overlap_majority_ha/1000,.34,label='Majority reference',color='#367b65')
ax.set_xticks(x,[f'SSP{i}' for i in range(1,6)]);ax.set_ylabel('Thousand ha');ax.set_title('(b) New cropland intersecting references',loc='left',weight='bold',fontsize=10.4);ax.grid(axis='y',alpha=.15)
fig.legend(*axs[0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.015),ncol=2,frameon=False)
fig.subplots_adjust(left=.085,right=.98,top=.89,bottom=.18,wspace=.31)
save(fig,'FigS5_Wetland_overlap')
fig,ax=plt.subplots(figsize=(8,4.2))
p=bench.query("region=='Uganda' and Chen_class!='Water'");x=np.arange(len(p))
ax.bar(x-.18,p.official_2015_ha/1e6,.36,color='#648f9b',label='UBOS/NFA 2015 grouped account');ax.bar(x+.18,p.Chen_2015_ha/1e6,.36,color='#bb8148',label='Chen 2015 baseline')
ax.set_xticks(x,['Cropland /\nfarmland','Forest / shrubs /\nbushland','Grassland /\npasture','Categorical\nurban']);ax.set_ylabel('Million ha');ax.grid(axis='y',alpha=.15);ax.legend(frameon=False,loc='upper right',fontsize=9)
fig.subplots_adjust(bottom=.22,left=.10,right=.98,top=.94)
save(fig,'FigS6_Official_baseline')
