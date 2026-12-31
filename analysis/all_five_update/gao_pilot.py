from pathlib import Path
import math,csv,json,sys
SCENARIO=sys.argv[1].upper() if len(sys.argv)>1 else "SSP2"
assert SCENARIO in {"SSP1","SSP2","SSP3","SSP4","SSP5"}
import numpy as np
from osgeo import gdal,ogr,osr
from scipy.sparse import csr_matrix,save_npz
gdal.UseExceptions();ogr.UseExceptions()
ROOT=Path(__file__).resolve().parent
s=ogr.Open(str(ROOT.parent/'Uganda_Climate_Services/inputs/UBOS_2024_subregions.gpkg'))
ly=s.GetLayerByName('subregions_analysis')
units=sorted([(f['code'],f['subregion'],f.GetGeometryRef().Clone()) for f in ly]);names=[u[1] for u in units]+['Uganda']
d=gdal.Open(str(ROOT/'ancillary-layers-geotiff/land_area_km2.tif'));gt=d.GetGeoTransform()
epsg=osr.SpatialReference();epsg.ImportFromWkt(d.GetProjection());epsg.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
assert epsg.IsGeographic() and len(units)==17
env=ly.GetExtent();x0=math.floor((env[0]-gt[0])/gt[1])-1;x1=math.ceil((env[1]-gt[0])/gt[1])+1;y0=math.floor((env[3]-gt[3])/gt[5])-1;y1=math.ceil((env[2]-gt[3])/gt[5])+1
nx=x1-x0;ny=y1-y0;window=(x0,y0,nx,ny);localgt=(gt[0]+x0*gt[1],gt[1],0,gt[3]+y0*gt[5],0,gt[5])
def read_window(ds):
 other=ds.GetGeoTransform()
 assert np.allclose([other[i] for i in [1,2,4,5]],[gt[i] for i in [1,2,4,5]],rtol=0,atol=1e-12)
 dx=(gt[0]-other[0])/gt[1];dy=(gt[3]-other[3])/gt[5]
 assert abs(dx-round(dx))<1e-5 and abs(dy-round(dy))<1e-5,(dx,dy)
 xx=x0+round(dx);yy=y0+round(dy)
 assert 0<=xx and xx+nx<=ds.RasterXSize and 0<=yy and yy+ny<=ds.RasterYSize
 return ds.ReadAsArray(xx,yy,nx,ny)
land=read_window(d).astype(float);mask=read_window(gdal.Open(str(ROOT/'ancillary-layers-geotiff/land_mask.tif')))
print("window",window,localgt,"land/mask",land.min(),land.max(),np.unique(mask,return_counts=True),flush=True)
assert np.all(np.isin(mask,[0,1]))
assert np.all(np.isfinite(land[mask==1])) and np.all((land[mask==1]>0)&(land[mask==1]<1.5))
ha=np.where(mask==1,land*100,0)
def weights(n):
 r=gdal.GetDriverByName('MEM').Create('',nx*n,ny*n,1,gdal.GDT_Byte);r.SetGeoTransform((localgt[0],gt[1]/n,0,localgt[3],0,gt[5]/n));r.SetProjection(epsg.ExportToWkt())
 v=ogr.GetDriverByName('Memory').CreateDataSource('');vl=v.CreateLayer('area',epsg,ogr.wkbMultiPolygon);vl.CreateField(ogr.FieldDefn('label',ogr.OFTInteger))
 for i,(_,_,geo) in enumerate(units):
  f=ogr.Feature(vl.GetLayerDefn());f['label']=i+1;f.SetGeometry(geo);vl.CreateFeature(f)
 gdal.RasterizeLayer(r,[1],vl,options=['ATTRIBUTE=label'])
 a=r.ReadAsArray()
 w=np.array([((a==i+1).reshape(ny,n,nx,n).mean(axis=(1,3))*ha).ravel() for i in range(len(units))])
 return csr_matrix(np.vstack((w,w.sum(axis=0))))
W=weights(10);W20=weights(20)
print("area national",W.sum(axis=1).A.ravel()[-1],W20.sum(axis=1).A.ravel()[-1],flush=True)
arr={};stocks=[];changes=[];checks=[]
files=[ROOT/'baseyear-netcdf/urb_frac_2000.nc']+sorted(ROOT.glob(f'{SCENARIO.lower()}-netcdf/*.nc'))
for f in files:
 ds=gdal.Open(str(f));a=read_window(ds).astype(float)
 print(f.name,"valid land",np.sum(np.isfinite(a[mask==1])),"of",np.sum(mask==1),"range",np.nanmin(a[mask==1]),np.nanmax(a[mask==1]),"nonland positives",np.sum((mask==0)&np.isfinite(a)&(a>0)),flush=True)
 assert np.all(np.isfinite(a[mask==1])) and np.all((a[mask==1]>=0)&(a[mask==1]<=1))
 assert not np.any((mask==0)&np.isfinite(a)&(a>0))
 a=np.where(mask==1,a,0)
 year=int(f.stem.split('_')[-1]);arr[year]=a
 v=W@a.ravel();v20=W20@a.ravel()
 assert abs(v[:-1].sum()-v[-1])<1e-6
 for j,name in enumerate(names):
  stocks.append(dict(scenario='base-year' if year==2000 else SCENARIO,year=year,subregion=name,urban_ha=v[j],urban_ha_boundary20=v20[j]))
for y0,y1 in [(2000,2010),(2010,2020),(2020,2030),(2020,2050),(2030,2050),(2050,2100),(2020,2100)]:
 x,y=arr[y0],arr[y1];diff=y-x
 vals=W@diff.ravel();vals20=W20@diff.ravel();gains=W@np.maximum(diff,0).ravel();losses=W@np.maximum(-diff,0).ravel()
 assert np.max(np.abs(vals-(gains-losses)))<1e-7
 assert np.max(np.abs(vals-(W@y.ravel()-W@x.ravel())))<1e-6
 assert abs(vals[:-1].sum()-vals[-1])<1e-6
 print(SCENARIO,y0,y1,"positive/zero/negative",sum(vals[:-1]>1e-8),sum(abs(vals[:-1])<=1e-8),sum(vals[:-1]<-1e-8),"national",vals[-1],"max boundary discrepancy",max(abs(vals[:-1]-vals20[:-1])),flush=True)
 for j,name in enumerate(names):
  changes.append(dict(scenario=SCENARIO,start=y0,end=y1,subregion=name,urban_start_ha=(W@x.ravel())[j],urban_end_ha=(W@y.ravel())[j],net_ha=vals[j],gross_increase_ha=gains[j],gross_decrease_ha=losses[j],net_ha_boundary20=vals20[j]))
 for j,name in enumerate(names):
  if (y0,y1)==(2020,2050): print(name,round(float((W@x.ravel())[j]),3),round(float((W@y.ravel())[j]),3),round(float(vals[j]),3),flush=True)
for fname,rows in [(f'Gao_{SCENARIO}_stocks.csv',stocks),(f'Gao_{SCENARIO}_changes.csv',changes)]:
 with (ROOT/fname).open('w',newline='') as f:
  writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)

save_npz(ROOT/'weights_10.npz',W,compressed=True)
save_npz(ROOT/'weights_20.npz',W20,compressed=True)
np.savez_compressed(ROOT/'fixed_grid.npz',gt=np.array(gt),window=np.array(window),land=ha,mask=mask,names=np.array(names),shape=np.array([d.RasterXSize,d.RasterYSize]),base=arr[2000])
np.savez_compressed(ROOT/f'{SCENARIO}_regional_arrays.npz',**{str(k):v.astype(np.float32) for k,v in arr.items()})
