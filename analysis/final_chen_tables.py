from pathlib import Path
import pandas as pd,numpy as np,shutil
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from openpyxl.styles import Font, PatternFill,Alignment
from openpyxl.utils import get_column_letter
R=Path(__file__).parent; F=R/'final_chen';D=F/'Repository_Data_Code'; C=R/'chen_pilot'; G=R/'all_five_update'
for folder in ['Submission','Supplementary_Figures']:(F/folder).mkdir(parents=True,exist_ok=True)
a=pd.read_csv(C/'Chen_stocks.csv');b=pd.read_csv(C/'Chen_changes.csv');m=pd.read_csv(C/'Chen_transition_matrices.csv');g=pd.read_csv(G/'Gao_All_SSP_stocks.csv');gc=pd.read_csv(G/'Gao_All_SSP_changes.csv');z=pd.read_csv(C/'Model_comparison_2030_2050.csv');wet=pd.read_csv(D/'Chen_cropland_wetland_overlap.csv');ref=pd.read_csv(D/'Wetland_reference.csv');persist=pd.read_csv(D/'Chen_transition_agreement.csv')
regmap=a.drop_duplicates('subregion').set_index('subregion').region
g['region']=g.subregion.map(regmap);gc['region']=gc.subregion.map(regmap)
sc=['SSP1_RCP26','SSP2_RCP45','SSP3_RCP70','SSP4_RCP60','SSP5_RCP85']
q=a.query("subregion!='Uganda'").groupby(['scenario','year','region','class_code','land_class'],as_index=False)[['area_ha','area_ha_boundary20']].sum()
r=b.query("subregion!='Uganda'").groupby(['scenario','start','end','region','class_code','land_class'],as_index=False)[['net_ha','gross_gain_ha','gross_loss_ha','net_boundary20_ha']].sum()
gu=g.query("subregion!='Uganda'").groupby(['scenario','year','region'],as_index=False)[['urban_ha','urban_ha_boundary20']].sum();gd=gc.query("subregion!='Uganda'").groupby(['scenario','start','end','region'],as_index=False)[['urban_start_ha','urban_end_ha','net_ha','gross_increase_ha','gross_decrease_ha','net_ha_boundary20']].sum()
# 2015 official stocks: comparison of approximate broad definitions, not class agreement.
off=pd.read_csv(D/'official_account_stocks.csv')
benchmark=[]
mapping={'Cropland':['Small-scale farmland','Commercial farmland'],'Forest and shrubland':['Broadleaved plantation','Coniferous plantation','THF well stocked','THF low stocked','Woodland','Bushland'],'Grassland and pasture':['Grassland'],'Water':['Open water'],'Categorical urban':['Built-up area']}
for reg in ['Uganda','Central','Eastern','Northern','Western']:
 for cl,classes in mapping.items():
  o=off[(off.region==reg)&(off.official_class.isin(classes))].closing_2015_ha.sum()
  c=a.query("year==2015 and subregion=='Uganda' and land_class==@cl").area_ha.iloc[0] if reg=='Uganda' else q.query("year==2015 and region==@reg and land_class==@cl").area_ha.iloc[0]
  benchmark.append(dict(region=reg,Chen_class=cl,official_approximate_group='; '.join(classes),official_2015_ha=o,Chen_2015_ha=c,difference_ha=c-o,ratio=c/o if o else np.nan))
bench=pd.DataFrame(benchmark)
for nm,t in [('Chen_stocks',a),('Chen_changes',b),('Chen_transition_matrices',m),('Gao_stocks',g),('Gao_changes',gc),('Four_region_Chen_stocks',q),('Four_region_Chen_changes',r),('Four_region_Gao_stocks',gu),('Four_region_Gao_changes',gd),('Model_comparison_2030_2050',z),('Official_2015_baseline_comparison',bench)]:t.to_csv(D/f'{nm}.csv',index=False)
# Compact main-text/supplement calculations: six model outputs separated.
national=b.query("subregion=='Uganda' and start==2020 and end==2050 and scenario in @sc")
national= national.pivot(index='scenario',columns='land_class',values='net_ha').reindex(sc).reset_index()
national['Gao_urban_ha']=gc.query("subregion=='Uganda' and start==2020 and end==2050").set_index('scenario').loc[[f'SSP{x}' for x in range(1,6)],'net_ha'].to_numpy()
national.to_csv(D/'National_2020_2050_summary.csv',index=False)
mm=m.query("subregion=='Uganda' and start==2020 and end==2050 and scenario in @sc and destination=='Cropland' and origin!='Cropland'").pivot(index='scenario',columns='origin',values='area_ha').reindex(sc)
tmp=b.query("subregion=='Uganda' and start==2020 and end==2050 and scenario in @sc and land_class=='Cropland'").set_index('scenario')
mm['Gross gain']=tmp.gross_gain_ha;mm['Gross loss']=tmp.gross_loss_ha;mm['Net']=tmp.net_ha;mm['Forest share pct']=100*mm['Forest and shrubland']/mm['Gross gain'];mm['Grass share pct']=100*mm['Grassland and pasture']/mm['Gross gain'];mm.reset_index().to_csv(D/'National_crop_origins.csv',index=False)
# Independent group reconciliation.
for t,pairs,keys in [(q,a,['scenario','year','class_code']),(r,b,['scenario','start','end','class_code']),(gu,g,['scenario','year']),(gd,gc,['scenario','start','end'])]:
 cols=[c for c in t.columns if c.endswith('_ha') or c.endswith('_ha_boundary20') or c=='net_boundary20_ha']
 x=t.groupby(keys)[cols].sum().sort_index(); y=pairs[pairs.subregion=='Uganda'].set_index(keys)[cols].sort_index()
 assert x.index.equals(y.index) and (x-y).abs().max().max()<1e-5
# Wetland and 2015 reference charts (supplement)
navy='#18394a';muted='#53697a';plt.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','font.size':9,'axes.spines.top':False,'axes.spines.right':False})
def save(fig,n):
 for ext in ['png','svg','tiff']:fig.savefig(F/'Supplementary_Figures'/f'{n}.{ext}',dpi=(600 if ext=='tiff' else 180),bbox_inches='tight',facecolor='white',**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}))
 plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(10,4.7))
fig.suptitle('Static aquatic reference and cropland expansion',x=.05,y=.98,ha='left',fontsize=17,weight='bold',color=navy)
fig.text(.05,.895,'National Chen–GLWD spatial coincidence, not observed conversion of wetlands',color=muted)
p=ref[ref.subregion!='Uganda'].groupby('region').sum(numeric_only=True).reindex(['Central','Eastern','Northern','Western'])/1e6
x=np.arange(4);ax=axs[0]
for k,(col,lab,c) in enumerate([('fixed_Chen_water_ha','Chen water','#4f9abe'),('dominant_GLWD_ha','GLWD dominant','#a1c8b0'),('majority_GLWD_ha','GLWD majority','#367b65')]):ax.bar(x+(k-1)*.25,p[col],.25,label=lab,color=c)
ax.set_xticks(x,p.index);ax.set_ylabel('Million ha');ax.set_title('a  Regional reference footprints',loc='left',weight='bold');ax.legend(frameon=False,fontsize=8);ax.grid(axis='y',alpha=.15)
p=wet.query("subregion=='Uganda' and start==2020 and end==2050 and scenario in @sc").set_index('scenario').reindex(sc)
ax=axs[1];x=np.arange(5)
ax.bar(x-.17,p.overlap_dominant_ha/1000,.34,label='Dominant',color='#a1c8b0');ax.bar(x+.17,p.overlap_majority_ha/1000,.34,label='Majority',color='#367b65');ax.set_xticks(x,[f'SSP{i}' for i in range(1,6)]);ax.set_ylabel('Thousand ha');ax.set_title('b  New cropland intersecting references',loc='left',weight='bold');ax.legend(frameon=False,fontsize=8);ax.grid(axis='y',alpha=.15)
fig.text(.05,.018,'Reference layers may overlap and must not be added. Two GLWD representations test sensitivity to the aquatic footprint definition.',fontsize=8.5,color=muted);fig.subplots_adjust(left=.095,right=.98,top=.76,bottom=.15,wspace=.31);save(fig,'FigS5_Wetland_overlap')
fig,ax=plt.subplots(figsize=(8,4.8));p=bench.query("region=='Uganda'");x=np.arange(len(p))
ax.bar(x-.18,p.official_2015_ha/1e6,.36,color='#648f9b',label='UBOS/NFA 2015 grouped account');ax.bar(x+.18,p.Chen_2015_ha/1e6,.36,color='#bb8148',label='Chen 2015 baseline')
ax.set_xticks(x,['Cropland /\nfarmland','Forest / shrubs /\nbushland','Grassland /\npasture','Water','Categorical\nurban'],fontsize=8.5);ax.set_ylabel('Million ha');ax.grid(axis='y',alpha=.15);ax.legend(frameon=False,loc='upper right',fontsize=8.5)
ax.set_title('2015 baseline plausibility: distinct class definitions',loc='left',weight='bold',fontsize=14,color=navy)
fig.text(.08,.02,'Official farmland, forest/bushland, grassland, water and built-up classes are approximate comparators, not equivalent definitions or accuracy observations.',fontsize=8,color=muted)
fig.subplots_adjust(bottom=.20,left=.1,right=.98,top=.89);save(fig,'FigS6_Official_baseline')
# Workbook contains all result categories and endpoint matrices separately.
sheets={'National summary':national,'National crop origins':mm.reset_index(),'Chen all stocks':a,'Chen all changes':b,'Chen matrix endpoints':m,'Four region stocks':q,'Four region changes':r,'Gao stocks':g,'Gao changes':gc,'Four region Gao stocks':gu,'Four region Gao changes':gd,'Wetland reference':ref,'Wetland overlap':wet,'Pathway agreement':persist,'Model comparison':z,'Official baseline comparison':bench,'Official account sources':off}
if (D/'GHSL_benchmark.csv').exists(): sheets['GHSL historical context']=pd.read_csv(D/'GHSL_benchmark.csv')
with pd.ExcelWriter(F/'Submission'/'Analysis_and_sensitivity_tables.xlsx',engine='openpyxl') as writer:
 pd.DataFrame({'Table':['Chen stock','Chen change','Chen transition','Gao stock/change','Wetland','Pathway agreement','Model comparison','Official 2015'],'Meaning':['All areas in hectares, 2015 baseline + 2020–2100 at 5-year intervals','Selected endpoint changes, not cumulative event totals','Origin/destination gross endpoint intersections','Fractional urban hectares, separate source, 2000 base; projected 2010 onward','GLWD reference footprints, potential overlaps only','Number of five pathways assigning same transition; not probability','Approximate cross-product comparison, divergent class/forcing definitions','Non-equivalent baseline comparison; not ground validation']}).to_excel(writer,sheet_name='Readme',index=False)
 for sn,t in sheets.items():t.to_excel(writer,sheet_name=sn,index=False)
 for ws in writer.book.worksheets:
  ws.freeze_panes='A2';ws.auto_filter.ref=ws.dimensions
  for c in ws[1]:c.fill=PatternFill('solid',fgColor='18394A');c.font=Font(color='FFFFFF',bold=True);c.alignment=Alignment(wrap_text=True)
  ws.row_dimensions[1].height=28
  for j,c in enumerate(ws[1],1):
   width=max(13,min(42,len(str(c.value))+3));ws.column_dimensions[get_column_letter(j)].width=width
print('All four-region totals reconciled, workbook generated.')
