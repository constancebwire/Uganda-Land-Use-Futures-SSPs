from pathlib import Path
import numpy as np,json
from osgeo import ogr,osr,gdal
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm,LogNorm
from matplotlib.patches import Patch
ROOT=Path(__file__).parent; F=ROOT/'final_chen'; I=ROOT/'Uganda_Climate_Services/inputs'; C=ROOT/'chen_pilot'; G=ROOT/'all_five_update'
for folder in ['Figures','Supplementary_Figures']:(F/folder).mkdir(parents=True,exist_ok=True)
A=np.load(C/'Chen_native_windows.npz');gt=tuple(A['gt']);ny,nx=A['Baseline_2015'].shape
source=ogr.Open(str(I/'UBOS_2024_subregions.gpkg'));ly=source.GetLayerByName('subregions_analysis')
units=sorted([(f['code'],f['subregion'],f['region'],f.GetGeometryRef().Clone()) for f in ly]);names=[u[1] for u in units]
d=gdal.Open(str(C/'global_LULC_2015.tif'));srs=d.GetSpatialRef();srs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
src=ly.GetSpatialRef().Clone();src.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER);tr=osr.CoordinateTransformation(src,srs)
units_proj=[(c,n,r,geo.Clone()) for c,n,r,geo in units]
for _,_,_,geo in units_proj:geo.Transform(tr)
def rasterize(un,shape,tf,ref):
 y,x=map(int,shape);mem=gdal.GetDriverByName('MEM').Create('',x,y,1,gdal.GDT_Byte);mem.SetGeoTransform(tf);mem.SetProjection(ref.ExportToWkt())
 v=ogr.GetDriverByName('Memory').CreateDataSource('');vl=v.CreateLayer('area',ref,ogr.wkbMultiPolygon);vl.CreateField(ogr.FieldDefn('label',ogr.OFTInteger))
 for i,(_,_,_,geo) in enumerate(un):
  f=ogr.Feature(vl.GetLayerDefn());f['label']=i+1;f.SetGeometry(geo);vl.CreateFeature(f)
 gdal.RasterizeLayer(mem,[1],vl,options=['ATTRIBUTE=label'])
 return mem.ReadAsArray()
idx=rasterize(units_proj,(ny,nx),gt,srs);inside=idx>0
gg=np.load(G/'fixed_grid.npz');g0=gg['gt'];x0,y0,gnx,gny=gg['window'];gagt=(g0[0]+x0*g0[1],g0[1],0,g0[3]+y0*g0[5],0,g0[5]);gmask=rasterize(units,(gny,gnx),gagt,src)>0
def extent(t,ns):return (t[0],t[0]+ns[1]*t[1],t[3]+ns[0]*t[5],t[3])
ex=extent(gt,(ny,nx));gx=extent(gagt,(gny,gnx));navy='#18394a';muted='#53697a'
SC=['SSP1_RCP26','SSP2_RCP45','SSP3_RCP70','SSP4_RCP60','SSP5_RCP85'];labs=['SSP1–2.6','SSP2–4.5','SSP3–7.0','SSP4–6.0','SSP5–8.5']
plt.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','font.size':9})
def save(fig,dname,n):
 for ext in ['png','svg','tiff']:
  fig.savefig(F/dname/f'{n}.{ext}',dpi=(600 if ext=='tiff' else 180),bbox_inches='tight',facecolor='white',**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}))
 plt.close(fig)
def bounds(ax,un,color='#4c6069',lw=.34):
 for _,_,_,geo in un:
  jo=json.loads(geo.ExportToJson());ps=jo['coordinates'] if jo['type']=='MultiPolygon' else [jo['coordinates']]
  for p in ps:
   a=np.array(p[0]);ax.plot(a[:,0],a[:,1],lw=lw,color=color)
def clean(ax,e):
 ax.set_xlim(e[0],e[1]);ax.set_ylim(e[2],e[3]);ax.set_aspect('equal');ax.axis('off')
def base_map(ax,a,cmap,norm=None):
 ax.imshow(np.where(inside,a,np.nan),extent=ex,origin='upper',cmap=cmap,norm=norm,interpolation='nearest')
 bounds(ax,units_proj);clean(ax,ex)
def top(fig,title,sub):
 fig.text(.035,.985,title,va='top',ha='left',fontsize=17.5,weight='bold',color=navy)
 fig.text(.035,.90 if fig.get_figheight()<7 else .935,sub,va='top',fontsize=9.6,color=muted)
def legend(fig,cols,labels,y=.065,ncol=4):
 fig.legend(handles=[Patch(facecolor=c,label=l) for c,l in zip(cols,labels)],loc='lower center',bbox_to_anchor=(.5,y),ncol=ncol,frameon=False,fontsize=8.5)
# Study-area figure
regnames=['Central','Eastern','Northern','Western'];colors=['#e3ac63','#9cb878','#8cbdd0','#b5a2d0'];a=np.zeros_like(idx,dtype=float)
for i,(_,_,r,_) in enumerate(units_proj):a[idx==i+1]=regnames.index(r)+1
a[(A['Baseline_2015']==1)&inside]=5
fig,ax=plt.subplots(figsize=(7,8.5));base_map(ax,a,ListedColormap([*colors,'#cae5ef']),BoundaryNorm(np.arange(.5,6.5),5))
offsets={'Kampala':(32, -20),'Bukedi':(35,-12),'Sebei':(28,0),'Bugisu':(28,0),'Rwenzori':(-25,-5),'Madi':(-8,10),'West Nile':(-20,-8)}
for _,n,_,geo in units_proj:
 pt=geo.PointOnSurface();px,py=pt.GetX(),pt.GetY();dx,dy=offsets.get(n,(0,0))
 ax.annotate(n,(px,py),xytext=(dx,dy),textcoords='offset points',ha='center',va='center',fontsize=8.7,color='#1b2f3c',bbox=dict(facecolor='white',alpha=.78,edgecolor='none',pad=1.0),arrowprops=dict(arrowstyle='-',lw=.45,color='#526673') if dx or dy else None)
ax.annotate('N',xy=(.94,.97),xytext=(.94,.89),xycoords='axes fraction',ha='center',fontsize=10,arrowprops=dict(arrowstyle='-|>',lw=1))
# CEA x-axis is true scale at standard parallel; scale refers to projected distance
ax.plot([ex[0]+.055*(ex[1]-ex[0]),ex[0]+.055*(ex[1]-ex[0])+100000],[ex[2]+.025*(ex[3]-ex[2])]*2,color='black',lw=2)
ax.text(ex[0]+.055*(ex[1]-ex[0])+50000,ex[2]+.042*(ex[3]-ex[2]),'100 km (grid)',ha='center',fontsize=8)
legend(fig,colors+['#cae5ef'],regnames+['Chen 2015 water'],y=.02,ncol=5);fig.subplots_adjust(left=.03,right=.97,top=.98,bottom=.07)
save(fig,'Figures','Fig1_Study_area')
# Chen transition maps
cols=['#e9e9df','#c4e0ea','#b86b32','#e3ad52','#388978','#8b79aa']
labs_c=['Unchanged','Water','Forest/shrubland → crop','Grassland/pasture → crop','Cropland → other','Other change']
fig,axs=plt.subplots(1,5,figsize=(14,5.2));top(fig,'Cropland conversion differs across pathways','Chen categorical transitions, 2020–2050; native equal-area grid, no resampling')
for ax,sc,l in zip(axs,SC,labs):
 x=A[f'{sc}_2020'];y=A[f'{sc}_2050'];q=np.zeros_like(x);q[(x==1)&(y==1)]=1
 q[(x!=y)&~((x==1)&(y==1))]=5;q[(x==2)&(y==5)]=2;q[(x==3)&(y==5)]=3;q[(x==5)&(y!=5)]=4
 base_map(ax,q,ListedColormap(cols),BoundaryNorm(np.arange(-.5,6.5),6));ax.set_title(l,fontsize=11,weight='bold',color=navy)
legend(fig,cols,labs_c,y=.05,ncol=3);fig.subplots_adjust(left=.025,right=.99,top=.80,bottom=.20,wspace=.06)
save(fig,'Figures','Fig5_Cropland_transition_maps')
# Gao fraction change maps - percentage points, shared color scale
fig,axs=plt.subplots(1,5,figsize=(14,5.1));top(fig,'Projected urban fraction increases across Uganda','Gao–Pesaresi 2020–2050, five SSPs; native geographic grid (fractional land coverage)')
norm=BoundaryNorm([0,.01,.1,1,5,15,35,100.001],7)
cols2=['#f1f0eb','#f5e1b5','#e9b86b','#d68038','#ad4c25','#753016','#45180d'];cm=ListedColormap(cols2)
for i,ax in enumerate(axs):
 p=np.load(G/f'SSP{i+1}_regional_arrays.npz');a=(p['2050'].astype(float)-p['2020'].astype(float))*100
 im=ax.imshow(np.where(gmask&gg['mask'].astype(bool),np.maximum(a,0),np.nan),extent=gx,origin='upper',cmap=cm,norm=norm,interpolation='nearest')
 bounds(ax,units);clean(ax,gx);ax.set_title(f'SSP{i+1}',weight='bold',color=navy,fontsize=11)
cax=fig.add_axes([.32,.115,.36,.032]);cb=fig.colorbar(im,cax=cax,orientation='horizontal',ticks=[0,.01,.1,1,5,15,35,100]);cb.ax.set_xticklabels(['0','0.01','0.1','1','5','15','35','100']);cb.set_label('Increase (percentage points; non-uniform bins)')
fig.text(.04,.012,'Negative changes, if present, are excluded from this positive-increase display; net areas in figures and tables retain the full signed differences.',fontsize=8.3,color=muted)
fig.subplots_adjust(left=.025,right=.99,top=.80,bottom=.23,wspace=.05);save(fig,'Figures','Fig6_Urban_fraction_maps')
# Chen full-cover snapshots, supplementary 5x3 for 2030, 2050, 2100
cols3=['#85bcd8','#287650','#bfcd82','#e3dbbf','#d49a3e','#a13f36','#dce9ef']
labels3=['Water','Forest/shrubland','Grassland/pasture','Barren','Cropland','Categorical urban','Permanent snow/ice']
fig,axs=plt.subplots(3,5,figsize=(13.5,12));top(fig,'Projected land cover at three planning horizons','Chen 1 km categories, all five pathways; Gao urban fractions are analysed separately')
for i,y in enumerate([2030,2050,2100]):
 for j,sc in enumerate(SC):
  ax=axs[i,j];base_map(ax,A[f'{sc}_{y}'],ListedColormap(cols3),BoundaryNorm(np.arange(.5,8.5),7))
  if i==0:ax.set_title(labs[j],weight='bold',color=navy,fontsize=10)
  if j==0:ax.text(-.09,.5,str(y),transform=ax.transAxes,rotation=90,ha='center',va='center',fontsize=11,weight='bold',color=navy)
legend(fig,cols3,labels3,y=.025,ncol=4);fig.subplots_adjust(left=.055,right=.99,top=.88,bottom=.08,wspace=.025,hspace=.08)
save(fig,'Supplementary_Figures','FigS1_LULC_snapshots')
# Consensus maps
from matplotlib.colors import BoundaryNorm
P=np.load(F/'map_intermediates.npz')
fig,axs=plt.subplots(1,3,figsize=(10,5.3));top(fig,'Where five pathways agree on crop conversion','Number of Chen SSPs producing the specified transition, 2020–2050; not occurrence probabilities')
c=['#eeeae1','#f5deb1','#e8bd75','#d68b48','#ba5d35','#823623']
for i,(ax,n) in enumerate(zip(axs,['All gross cropland gain','Forest/shrubland to cropland','Grassland/pasture to cropland'])):
 q=P[f'2020_2050_{n}'];base_map(ax,q,ListedColormap(c),BoundaryNorm(np.arange(-.5,6.5),6));ax.set_title(['Any new cropland','Forest/shrubland → crop','Grassland/pasture → crop'][i],fontsize=10,weight='bold',color=navy)
legend(fig,c,[str(i) for i in range(6)],y=.07,ncol=6);fig.text(.5,.025,'Number of scenarios (0–5)',ha='center',fontsize=9,color=muted);fig.subplots_adjust(left=.025,right=.99,top=.82,bottom=.15,wspace=.08)
save(fig,'Supplementary_Figures','FigS2_Scenario_agreement')
# Static wetland reference map, native GLWD grid, plus Chen water sampled from nearest grid for display.
gd=gdal.Open(str(I/'GLWD_main_class.tif'));gm=gdal.Open(str(I/'GLWD_main_class_50pct.tif'));t=gd.GetGeoTransform();a=gd.ReadAsArray();m=gm.ReadAsArray();wet=(a>=8)&(a<=32);maj=(m>=8)&(m<=32)
ginside=rasterize(units,a.shape,t,src)>0
from pyproj import Transformer,CRS
fwd=Transformer.from_crs(4326,CRS.from_wkt(srs.ExportToWkt()),always_xy=True)
xx=t[0]+(np.arange(a.shape[1])+.5)*t[1];yy=t[3]+(np.arange(a.shape[0])+.5)*t[5];xxp,_=fwd.transform(xx,np.zeros_like(xx));_,yyp=fwd.transform(np.zeros_like(yy),yy)
ix=np.floor((xxp-gt[0])/gt[1]).astype(int);iy=np.floor((yyp-gt[3])/gt[5]).astype(int)
goodx=(ix>=0)&(ix<nx);goody=(iy>=0)&(iy<ny);water=np.zeros(a.shape,bool);water[np.ix_(goody,goodx)]=A['Baseline_2015'][np.ix_(iy[goody],ix[goodx])]==1
q=np.zeros(a.shape);q[water]=1;q[wet&~water]=2;q[maj&~water]=3
fig,ax=plt.subplots(figsize=(7,7.8));ex2=extent(t,a.shape);co=['#eae8df','#92c2df','#b1d0af','#377c68'];ax.imshow(np.where(ginside,q,np.nan),extent=ex2,cmap=ListedColormap(co),norm=BoundaryNorm(np.arange(-.5,4.5),4),interpolation='nearest');bounds(ax,units);clean(ax,gx)
ax.set_title('Static surface-water and wetland reference',loc='left',weight='bold',fontsize=14,color=navy);legend(fig,co,['Other','Chen fixed water','GLWD dominant wetland','GLWD majority wetland'],y=.035,ncol=2);fig.text(.5,.012,'Display precedence: fixed water, then majority and dominant wetland. Reference footprints overlap.',ha='center',fontsize=7.8,color=muted);fig.subplots_adjust(bottom=.1,top=.94)
save(fig,'Supplementary_Figures','FigS3_Wetland_reference')
