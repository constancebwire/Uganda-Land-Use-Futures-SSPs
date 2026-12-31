from pathlib import Path
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
R=Path(__file__).parent
a=pd.read_csv(R/'Chen_stocks.csv');b=pd.read_csv(R/'Chen_changes.csv')
g=pd.read_csv(R.parent/'all_five_update/Gao_All_SSP_stocks.csv');gc=pd.read_csv(R.parent/'all_five_update/Gao_All_SSP_changes.csv')
z=pd.read_csv(R.parent/'zhang_pilot/Zhang_full_domain_changes.csv')
w=pd.read_csv(R.parent/'Uganda_Climate_Services/tables/gross_net_class_summary.csv')
sc=['SSP1_RCP26','SSP2_RCP45','SSP3_RCP70','SSP4_RCP60','SSP5_RCP85'];ss=[f'SSP{x}' for x in range(1,6)]
labels=['SSP1–2.6','SSP2–4.5','SSP3–7.0','SSP4–6.0','SSP5–8.5'];colors=['#26846d','#327ba4','#a56a9e','#bc9439','#b3423f'];navy='#18394a';muted='#53697a'
regmap=a.query("subregion!='Uganda'").drop_duplicates('subregion').set_index('subregion').region.to_dict()
classes=['Cropland','Forest and shrubland','Grassland and pasture']
names=['Buganda','Kampala','Busoga','Bugisu','Bukedi','Teso','Sebei','Acholi','Lango','Karamoja','West Nile','Madi','Ankole','Kigezi','Bunyoro','Tooro','Rwenzori'];regs=['Central','Eastern','Northern','Western']
plt.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','font.size':9,'axes.spines.top':False,'axes.spines.right':False})
def save(fig,n):
 for ext in ['png','svg','tiff']:fig.savefig(R/f'{n}.{ext}',dpi=(600 if ext=='tiff' else 180),bbox_inches='tight',facecolor='white',**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}))
 plt.close(fig)
fig,axs=plt.subplots(2,3,figsize=(12.2,7.7));fig.suptitle('Uganda | Chen land-cover trajectories and Gao urban expansion',x=.05,y=.98,ha='left',fontsize=17.8,weight='bold',color=navy)
fig.text(.05,.926,'Chen 2015 baseline and five-year projections; Gao fractional urban extent analysed separately',fontsize=10,color=muted)
for i,cl in enumerate(classes+['Water']):
 ax=axs.flat[i];q=a[(a.land_class==cl)&(a.subregion=='Uganda')]
 val=q[q.year==2015].area_ha.iloc[0]/1e6
 ax.scatter(2015,val,color='#24343e',marker='D',s=30,zorder=4,label='Chen 2015 baseline')
 for s,lab,col in zip(sc,labels,colors):
  if cl=='Water' and s!=sc[0]:continue
  p=q[q.scenario==s].sort_values('year')
  ax.plot([2015,*p.year],[val,*p.area_ha/1e6],color=col if cl!='Water' else '#2478a9',marker='o',ms=2.5,lw=1.8,label=lab)
 ax.set_title(f'{chr(97+i)}  {cl}',loc='left',fontsize=11.3,weight='bold',color=navy);ax.set_ylabel('Million ha');ax.set_xticks([2015,2030,2050,2075,2100]);ax.grid(axis='y',alpha=.15)
 if cl=='Water':
  ax.set_ylim(3.72,3.8);ax.annotate('Fixed at 3.763 million ha\nin all scenarios',xy=(2060,val),xytext=(2060,3.784),ha='center',color='#2478a9')
 if cl=='Grassland and pasture':ax.set_ylim(bottom=0)
ax=axs.flat[4];q=g[g.subregion=='Uganda']
for s,col in zip(ss,colors):
 p=q[q.scenario==s].sort_values('year');ax.plot(p.year,p.urban_ha/1e6,marker='o',ms=2.7,lw=1.8,color=col)
ax.set_title('e  Fractional urban land (Gao)',loc='left',fontsize=11.3,weight='bold',color=navy);ax.set_ylabel('Million ha');ax.set_xticks([2010,2030,2050,2070,2100]);ax.grid(axis='y',alpha=.15)
ax=axs.flat[5];ax.axis('off');ax.set_title('f  What the models can represent',loc='left',fontsize=11.3,weight='bold',color=navy)
ax.text(.0,.91,'Chen: three vegetation classes',fontsize=10.2,weight='bold',transform=ax.transAxes,color=navy);ax.text(0,.78,'Water is held constant; barren area disappears\nby 2020 and snow/ice is absent in this grid.\nWetlands have no separate projected class.',fontsize=9.4,transform=ax.transAxes,va='top',linespacing=1.65,color=muted)
ax.text(0,.35,'Gao: urban land fraction',fontsize=10.2,weight='bold',transform=ax.transAxes,color=navy);ax.text(0,.24,'Separate SSP-only urban model; do not sum\nwith Chen land-cover stocks.',fontsize=9.4,transform=ax.transAxes,va='top',linespacing=1.65,color=muted)
fig.legend(*axs.flat[0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.50,.065),ncol=6,frameon=False)
fig.text(.05,.018,'Lines connect released endpoints; the 2015 baseline is an ESA-CCI-derived model input. The RCP labels apply only to Chen. Gao is SSP-consistent, without a specific RCP pairing.',fontsize=8.5,color=muted)
fig.subplots_adjust(left=.085,right=.98,top=.85,bottom=.15,wspace=.31,hspace=.48)
save(fig,'01_Chen_Gao_National_Trajectories')
# Regional and subregional change figures
gch=gc[(gc.start==2020)&(gc.end==2050)&(gc.subregion!='Uganda')].copy();gch['region']=gch.subregion.map(regmap)
ch=b[(b.start==2020)&(b.end==2050)&(b.subregion!='Uganda')&b.scenario.isin(sc)].copy();ch['pathway']=ch.scenario.str[:4]
for group,order,fname in [('region',regs,'02_Chen_Gao_Four_Regions'),('subregion',names,'03_Chen_Gao_17_Subregions')]:
 fig,axs=plt.subplots(1,4,figsize=(13.1,7.3 if group=='subregion' else 5.0));fig.suptitle(f'Uganda | {"17 subregions" if group=="subregion" else "Four regions"}: land-cover and urban change, 2020–2050',x=.04,y=.98,ha='left',fontsize=17.5,weight='bold',color=navy)
 fig.text(.04,.925 if group=='subregion' else .885,'Chen terrestrial categories and separate Gao–Pesaresi urban fractions; change in thousand hectares',fontsize=10,color=muted)
 for i,cl in enumerate(classes+['Fractional urban (Gao)']):
  ax=axs[i];u=cl.startswith('Fractional')
  tab=(gch.groupby([group,'scenario']).net_ha.sum().unstack() if u else ch[ch.land_class==cl].groupby([group,'pathway']).net_ha.sum().unstack()).reindex(index=order,columns=ss)
  m=tab.to_numpy()/1000
  if u:im=ax.imshow(m,cmap='YlOrBr',vmin=0,vmax=max(m.max(),1),aspect='auto')
  else:
   v=max(abs(m.min()),abs(m.max()),1);im=ax.imshow(m,cmap='BrBG',norm=TwoSlopeNorm(vmin=-v,vcenter=0,vmax=v),aspect='auto')
  ax.set_title(f'{chr(97+i)}  {cl}',fontsize=10.5,weight='bold',loc='left',color=navy)
  ax.set_xticks(range(5),ss,fontsize=7.6);ax.set_yticks(range(len(order)),order if i==0 else ['']*len(order),fontsize=8.8)
  for k in range(len(order)):
   for j in range(5):
    x=m[k,j];t='0' if abs(x)<1e-9 else (f'{"+" if x>0 else "−"}<0.1' if abs(x)<.1 else f'{x:+.1f}')
    col='white' if ((u and im.norm(x)>.72) or (not u and abs(im.norm(x)-.5)>.35)) else '#1c3038'
    ax.text(j,k,t,ha='center',va='center',fontsize=7.3,color=col)
  if group=='subregion':
   for y in [1.5,6.5,11.5]:ax.axhline(y,color='white',lw=1.5)
  for sp in ax.spines.values():sp.set_visible(False)
  cb=fig.colorbar(im,ax=ax,orientation='horizontal',pad=.08,fraction=.04,shrink=.94);cb.ax.tick_params(labelsize=7);cb.set_label('thousand ha',fontsize=8)
 fig.text(.04,.018,'2020 and 2050 are projected endpoints. Zero denotes unchanged net area, not absence of land cover. Chen SSP4–6.0; Gao SSPs do not have a specified RCP pairing.',fontsize=8.5,color=muted)
 fig.subplots_adjust(left=.11,right=.99,top=.85 if group=='subregion' else .73,bottom=.10 if group=='subregion' else .23,wspace=.19)
 save(fig,fname)
# Comparison model direction for common broad classes. Keep separate definitions and supports.
q=b.query("start==2030 and end==2050 and subregion=='Uganda' and scenario in @sc").copy();q['pathway']=q.scenario.str[:4]
zz=z.query("start==2030 and end==2050 and subregion=='Uganda'")
ww=w.query("start==2030 and end==2050 and subregion=='Uganda' and scenario in [1,2,3,4,5]").copy();ww['pathway']='SSP'+ww.scenario.astype(str)
cmp=[]
for j,(cl,zcl,wcl) in enumerate(zip(classes,['Cropland','Forest','Grassland'],[['Cropland'],['Managed forest','Unmanaged forest'],['Pasture/rangeland','Unmanaged grass/shrubland']])):
 for s in ss:
  for model,val in [('Chen',q.query("land_class==@cl and pathway==@s").net_ha.sum()),('Zhang',zz.query("land_class==@zcl and scenario==@s").net_ha.sum()),('Woodman',ww.query("land_class in @wcl and pathway==@s").net_ha.sum())]:
   cmp.append(dict(land_class=cl,scenario=s,model=model,change_ha=val))
cm=pd.DataFrame(cmp);cm.to_csv(R/'Model_comparison_2030_2050.csv',index=False)
fig,axs=plt.subplots(1,3,figsize=(12,4.8));fig.suptitle('Uganda | Land-cover models disagree on future change',x=.05,y=.98,ha='left',fontsize=18,weight='bold',color=navy)
fig.text(.05,.9,'National net change, 2030–2050; three downscaled products with distinct model assumptions',fontsize=10,color=muted)
for i,cl in enumerate(classes):
 ax=axs[i];p=cm[cm.land_class==cl].pivot(index='scenario',columns='model',values='change_ha').reindex(ss)/1e6
 for j,(model,col) in enumerate(zip(['Woodman','Zhang','Chen'],['#8d9da2','#588ab0','#a37143'])):
  ax.bar(np.arange(5)+(j-1)*.25,p[model],.25,color=col,label=model)
 ax.axhline(0,color='#33444a',lw=.8);ax.grid(axis='y',alpha=.16);ax.set_title(['a  Cropland','b  Broad forest/woody cover','c  Grassland/pasture proxies'][i],loc='left',fontsize=11,weight='bold',color=navy);ax.set_xticks(range(5),ss);ax.set_ylabel('Change (million ha)')
fig.legend(*axs[0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.50,.065),ncol=3,frameon=False)
fig.text(.045,.018,'Native supports and class definitions differ. Woodman and Chen SSP4–6.0, Zhang SSP4–3.4. Grassland and forest categories are approximate comparisons, not interchangeable land classes.',fontsize=8.2,color=muted)
fig.subplots_adjust(left=.08,right=.985,top=.77,bottom=.18,wspace=.34);save(fig,'04_Three_Model_Comparison')
