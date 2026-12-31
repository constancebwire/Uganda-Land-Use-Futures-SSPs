from pathlib import Path
import math,csv
import numpy as np
from osgeo import gdal,ogr,osr
gdal.UseExceptions();ogr.UseExceptions()
ROOT=Path(__file__).resolve().parent
I=ROOT.parents[1]/'Uganda_Climate_Services/inputs'
s=ogr.Open(str(I/'UBOS_2024_subregions.gpkg'));ly=s.GetLayerByName('subregions_analysis')
units=sorted([(f['code'],f['subregion'],f.GetGeometryRef().Clone()) for f in ly]);names=[u[1] for u in units]+['Uganda']
gdal.SetConfigOption('GDAL_DISABLE_READDIR_ON_OPEN','EMPTY_DIR')
gdal.SetConfigOption('CPL_VSIL_CURL_ALLOWED_EXTENSIONS','.tif')
def url(year):return f'/vsicurl/https://jrc-ghsl.s3.eu-central-1.amazonaws.com/ghs-built-s/r2023a/54009/100m/{year}/GHS_BUILT_S_E{year}_GLOBE_R2023A_54009_100_V1_0.tif'
ds=gdal.Open(url(2020));gt=ds.GetGeoTransform();crs=osr.SpatialReference();crs.ImportFromWkt(ds.GetProjection());crs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
ll=ly.GetSpatialRef().Clone();ll.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER);ct=osr.CoordinateTransformation(ll,crs)
v=ogr.GetDriverByName('Memory').CreateDataSource('');vl=v.CreateLayer('area',crs,ogr.wkbMultiPolygon);vl.CreateField(ogr.FieldDefn('label',ogr.OFTInteger))
for i,(_,_,geom) in enumerate(units):
 g=geom.Clone();g.Transform(ct);f=ogr.Feature(vl.GetLayerDefn());f['label']=i+1;f.SetGeometry(g);vl.CreateFeature(f)
e=vl.GetExtent();x0=math.floor((e[0]-gt[0])/gt[1])-1;x1=math.ceil((e[1]-gt[0])/gt[1])+1;y0=math.floor((e[3]-gt[3])/gt[5])-1;y1=math.ceil((e[2]-gt[3])/gt[5])+1;nx=x1-x0;ny=y1-y0
win=(x0,y0,nx,ny);localgt=(gt[0]+x0*gt[1],gt[1],0,gt[3]+y0*gt[5],0,gt[5]);print("GHSL window",win,localgt,flush=True)
rows=[]
for year in [2010,2020]:
 local=ROOT/f'GHSL_{year}_Uganda_100m.tif'
 if not local.exists():
  d=gdal.Translate(str(local),url(year),srcWin=win,creationOptions=['COMPRESS=DEFLATE','TILED=YES'])
  d=None
 d=gdal.Open(str(local));assert d.GetGeoTransform()==localgt
 a=d.ReadAsArray();nod=d.GetRasterBand(1).GetNoDataValue();valid=a!=nod;assert a[valid].max()<=10000
 print(year,"valid",valid.sum(),"max",a[valid].max(),flush=True)
 for n in [1,2]:
  # Process stripes so the boundary sensitivities do not allocate national arrays at subpixel resolution.
  sums=np.zeros(18);coverage=np.zeros(18);missing=np.zeros(18)
  for off in range(0,ny,256):
   h=min(256,ny-off)
   r=gdal.GetDriverByName('MEM').Create('',nx*n,h*n,1,gdal.GDT_Byte);r.SetGeoTransform((localgt[0],gt[1]/n,0,localgt[3]+off*gt[5],0,gt[5]/n));r.SetProjection(crs.ExportToWkt());gdal.RasterizeLayer(r,[1],vl,options=['ATTRIBUTE=label'])
   labels=r.ReadAsArray();part=a[off:off+h];mask=valid[off:off+h];values=np.where(mask,part,0).astype(float).ravel()/1e4
   for i in range(n):
    for j in range(n):
     lab=labels[i::n,j::n].ravel()
     sums+=np.bincount(lab,weights=values,minlength=18)/n**2
     coverage+=np.bincount(lab,weights=mask.ravel(),minlength=18)/n**2
     missing+=np.bincount(lab,weights=(~mask).ravel(),minlength=18)/n**2
  for i,name in enumerate(names):
   k=i+1;area=sums[k] if k<=17 else sums[1:].sum();cov=coverage[k] if k<=17 else coverage[1:].sum();miss=missing[k] if k<=17 else missing[1:].sum()
   rows.append(dict(year=year,subregion=name,boundary_subpixels=n,built_surface_ha=area,valid_grid_area_ha=cov,nodata_grid_area_ha=miss))
   if n==2:print(year,name,round(area,3),round(miss,3),flush=True)
with (ROOT/'GHSL_benchmark.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
