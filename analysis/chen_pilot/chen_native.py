from pathlib import Path
import csv, zipfile, re, math, hashlib
import numpy as np
from osgeo import gdal, ogr, osr
from scipy.sparse import csr_matrix
gdal.UseExceptions();ogr.UseExceptions()
ROOT=Path(__file__).resolve().parent
I=ROOT.parent/'Uganda_Climate_Services/inputs'
Z=ROOT/'Chen_7_types.zip'
assert hashlib.file_digest(Z.open('rb'),'md5').hexdigest()=='b6965af11cdc34dd465a4726b34bc3bd'
s=ogr.Open(str(I/'UBOS_2024_subregions.gpkg'));ly=s.GetLayerByName('subregions_analysis')
units=sorted([(f['code'],f['subregion'],f['region'],f.GetGeometryRef().Clone()) for f in ly]);names=[u[1] for u in units]+['Uganda']
C={1:'Water',2:'Forest and shrubland',3:'Grassland and pasture',4:'Barren',5:'Cropland',6:'Categorical urban',7:'Permanent snow and ice'}
pairs=['SSP1_RCP26','SSP2_RCP45','SSP3_RCP70','SSP4_RCP60','SSP5_RCP85','SSP4_RCP34']
years=list(range(2020,2101,5))
with zipfile.ZipFile(Z) as z:
 z.extract('global_LULC_2015.tif',ROOT)
 print(z.read('readme.txt').decode('utf-8-sig',errors='replace'),flush=True)
d=gdal.Open(str(ROOT/'global_LULC_2015.tif'));gt=d.GetGeoTransform();fullsize=(d.RasterXSize,d.RasterYSize);srs=d.GetSpatialRef();srs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
assert abs(gt[1]*gt[5])==1e6 and gt[2]==gt[4]==0
src=ly.GetSpatialRef().Clone();src.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
trans=osr.CoordinateTransformation(src,srs)
for _,_,_,geom in units:geom.Transform(trans)
ext=np.array([u[3].GetEnvelope() for u in units]);x0=math.floor((ext[:,0].min()-gt[0])/gt[1])-1;x1=math.ceil((ext[:,1].max()-gt[0])/gt[1])+1
y0=math.floor((ext[:,3].max()-gt[3])/gt[5])-1;y1=math.ceil((ext[:,2].min()-gt[3])/gt[5])+1
nx,ny=x1-x0,y1-y0;window=(x0,y0,nx,ny);localgt=(gt[0]+x0*gt[1],gt[1],0,gt[3]+y0*gt[5],0,gt[5])
print('Native window',window,localgt,flush=True)
def weights(n):
 r=gdal.GetDriverByName('MEM').Create('',nx*n,ny*n,1,gdal.GDT_Byte);r.SetGeoTransform((localgt[0],localgt[1]/n,0,localgt[3],0,localgt[5]/n));r.SetProjection(srs.ExportToWkt())
 v=ogr.GetDriverByName('Memory').CreateDataSource('');vl=v.CreateLayer('area',srs,ogr.wkbMultiPolygon);vl.CreateField(ogr.FieldDefn('label',ogr.OFTInteger))
 for i,(_,_,_,geo) in enumerate(units):
  f=ogr.Feature(vl.GetLayerDefn());f['label']=i+1;f.SetGeometry(geo);vl.CreateFeature(f)
 gdal.RasterizeLayer(r,[1],vl,options=['ATTRIBUTE=label'])
 w=np.zeros((17,ny,nx),np.float64)
 for j in range(0,ny,32):
  h=min(ny-j,32);a=r.ReadAsArray(0,j*n,nx*n,h*n).reshape(h,n,nx,n)
  for i in range(17):w[i,j:j+h]=((a==i+1).sum(axis=(1,3))*(100/n**2))
 w=w.reshape(17,-1);return csr_matrix(np.vstack((w,w.sum(axis=0))))
W=weights(10);W20=weights(20)
mask=W.sum(axis=0).A.ravel()>0;mask20=W20.sum(axis=0).A.ravel()>0
def read(ds):
 assert ds.GetSpatialRef().IsSame(srs),ds.GetProjection()
 g=ds.GetGeoTransform();assert g[1]==gt[1] and g[5]==gt[5] and g[2]==g[4]==0
 offx=(localgt[0]-g[0])/g[1];offy=(localgt[3]-g[3])/g[5]
 assert abs(offx-round(offx))<1e-6 and abs(offy-round(offy))<1e-6,(offx,offy)
 a=ds.ReadAsArray(round(offx),round(offy),nx,ny)
 assert np.isin(a.ravel()[mask|mask20],list(C)).all(),np.unique(a.ravel()[mask|mask20])
 return a
base=read(d);d=None
arrays={('Baseline',2015):base}
with zipfile.ZipFile(Z) as z:
 for scenario in pairs:
  for year in years:
   f=f'{scenario}/global_{scenario}_{year}.tif';p=ROOT/'_temp.tif';p.write_bytes(z.read(f))
   ds=gdal.Open(str(p));a=read(ds);ds=None;p.unlink()
   arrays[scenario,year]=a
  print(scenario,'read',flush=True)
stock=[];changes=[];matrices=[];max_res=0;count=0;fixedwater=0;max_stock=0;max_national=0
def region(j):return units[j][2] if j<17 else 'National'
for (sc,y),a in arrays.items():
 fixedwater+=int(np.array_equal(a.ravel()[mask|mask20]==1,base.ravel()[mask|mask20]==1))
 z=np.zeros(18)
 for k,label in C.items():
  values=W@(a==k).ravel();alt=W20@(a==k).ravel();z+=values
  max_national=max(max_national,abs(values[:-1].sum()-values[-1]))
  for j,n in enumerate(names):stock.append(dict(scenario=sc,year=y,subregion=n,region=region(j),class_code=k,land_class=label,area_ha=values[j],area_ha_boundary20=alt[j]))
 max_stock=max(max_stock,float(np.max(np.abs(z-W.sum(axis=1).A.ravel()))))
for scenario in pairs:
 for y0,y1 in [(2015,2020),(2015,2030),(2015,2050),(2015,2100),(2020,2030),(2020,2050),(2030,2050),(2050,2100),(2020,2100)]:
  x=arrays[('Baseline' if y0==2015 else scenario,y0)];y=arrays[scenario,y1]
  mat=np.zeros((18,7,7))
  for k in C:
   for l in C:
    vals=W@((x==k)&(y==l)).ravel();mat[:,k-1,l-1]=vals
    for j,n in enumerate(names):matrices.append(dict(scenario=scenario,start=y0,end=y1,subregion=n,region=region(j),origin=C[k],destination=C[l],area_ha=vals[j]))
  assert np.max(abs(mat.sum(axis=(1,2))-W.sum(axis=1).A.ravel()))<1e-5
  for k,label in C.items():
   diff=(y==k).astype(float)-(x==k).astype(float)
   net=W@diff.ravel();gain=W@np.maximum(diff,0).ravel();loss=W@np.maximum(-diff,0).ravel();net20=W20@diff.ravel()
   max_res=max(max_res,float(np.max(np.abs(net-(gain-loss)))),float(np.max(np.abs(net-(mat[:,:,k-1].sum(axis=1)-mat[:,k-1,:].sum(axis=1))))))
   max_national=max(max_national,abs(net[:-1].sum()-net[-1]))
   count+=len(net)
   for j,n in enumerate(names):changes.append(dict(scenario=scenario,start=y0,end=y1,subregion=n,region=region(j),class_code=k,land_class=label,net_ha=net[j],gross_gain_ha=gain[j],gross_loss_ha=loss[j],net_boundary20_ha=net20[j]))
for f,rows in [('Chen_stocks.csv',stock),('Chen_changes.csv',changes),('Chen_transition_matrices.csv',matrices)]:
 with (ROOT/f).open('w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
assert max_res<1e-5 and max_stock<1e-5 and max_national<1e-5
print('Verified',count,'stock/gain/loss regional balances; max residual ha',max_res,'stock closure',max_stock,'national closure',max_national,'fixed water masks',fixedwater,'of',len(arrays),'national full area ha',W.sum(axis=1).A.ravel()[-1],flush=True)
np.savez_compressed(ROOT/'Chen_native_windows.npz',gt=localgt,**{f'{s}_{y}':a for (s,y),a in arrays.items()})
