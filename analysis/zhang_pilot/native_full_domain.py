from pathlib import Path
import numpy as np,csv,math
from osgeo import gdal,ogr,osr
from scipy.sparse import csr_matrix
from pyproj import CRS,Transformer,Geod
gdal.UseExceptions();ogr.UseExceptions()
ROOT=Path(__file__).resolve().parent
I=ROOT.parent/'Uganda_Climate_Services/inputs'
s=ogr.Open(str(I/'UBOS_2024_subregions.gpkg'));ly=s.GetLayerByName('subregions_analysis')
units=sorted([(f['code'],f['subregion'],f['region'],f.GetGeometryRef().Clone()) for f in ly]);names=[u[1] for u in units]+['Uganda']
d=gdal.Open(str(I/'Zhang_history_2020.tif'));gt=d.GetGeoTransform();nx,ny=d.RasterXSize,d.RasterYSize
dst=osr.SpatialReference();dst.ImportFromWkt(d.GetProjection());dst.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
src=ly.GetSpatialRef().Clone();src.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
trans=osr.CoordinateTransformation(src,dst)
for _,_,_,geom in units:geom.Transform(trans)
to_geo=Transformer.from_crs(CRS.from_wkt(d.GetProjection()),4326,always_xy=True);geod=Geod(ellps='WGS84')
area=[]
for i in range(ny):
 x,y=gt[0],gt[3]+i*gt[5];xx,yy=x+gt[1],y+gt[5]
 lons,lats=to_geo.transform([x,xx,xx,x],[y,y,yy,yy]);area.append(abs(geod.polygon_area_perimeter(lons,lats)[0])/1e4)
ha=np.broadcast_to(np.array(area)[:,None],(ny,nx))
def weights(n):
 r=gdal.GetDriverByName('MEM').Create('',nx*n,ny*n,1,gdal.GDT_Byte);r.SetGeoTransform((gt[0],gt[1]/n,0,gt[3],0,gt[5]/n));r.SetProjection(dst.ExportToWkt())
 v=ogr.GetDriverByName('Memory').CreateDataSource('');vl=v.CreateLayer('area',dst,ogr.wkbMultiPolygon);vl.CreateField(ogr.FieldDefn('label',ogr.OFTInteger))
 for i,(_,_,_,geo) in enumerate(units):
  f=ogr.Feature(vl.GetLayerDefn());f['label']=i+1;f.SetGeometry(geo);vl.CreateFeature(f)
 gdal.RasterizeLayer(r,[1],vl,options=['ATTRIBUTE=label'])
 a=r.ReadAsArray()
 w=np.array([((a==i+1).reshape(ny,n,nx,n).mean(axis=(1,3))*ha).ravel() for i in range(len(units))])
 return csr_matrix(np.vstack((w,w.sum(axis=0))))
W=weights(10);W20=weights(20)
files=[I/'Zhang_history_2020.tif']+sorted(I.glob('Zhang_ssp*.tif'))
cl={1:'Cropland',2:'Forest',3:'Grassland',4:'Urban',5:'Barren',6:'Water'}
arr={};stocks=[];changes=[];max_res=0;count=0
for f in files:
 ds=gdal.Open(str(f));assert np.allclose(ds.GetGeoTransform(),gt,rtol=0,atol=1e-8);assert (ds.RasterXSize,ds.RasterYSize)==(nx,ny)
 a=ds.ReadAsArray();assert np.isin(a,list(cl)).all()
 year=int(f.stem.split('_')[-1]);scenario='2020 simulation' if year==2020 else f.stem.split('_')[1].upper()
 arr[scenario,year]=a
 for k,label in cl.items():
  values=W@(a==k).ravel();alt=W20@(a==k).ravel()
  for j,n in enumerate(names):
   stocks.append(dict(scenario=scenario,year=year,subregion=n,region=units[j][2] if j<17 else 'National',class_code=k,land_class=label,area_ha=values[j],area_ha_boundary20=alt[j]))
  assert abs(values[:-1].sum()-values[-1])<1e-5
 check=np.sum([W@(a==k).ravel() for k in cl],axis=0);assert np.max(np.abs(check-W.sum(axis=1).A.ravel()))<1e-5
for scenario in [f'SSP{x}' for x in range(1,6)]:
 for y0,y1 in [(2020,2030),(2020,2050),(2030,2050),(2050,2100),(2020,2100)]:
  x=arr[('2020 simulation' if y0==2020 else scenario,y0)];y=arr[scenario,y1]
  for k,label in cl.items():
   diff=(y==k).astype(float)-(x==k).astype(float)
   net=W@diff.ravel();gain=W@np.maximum(diff,0).ravel();loss=W@np.maximum(-diff,0).ravel();net20=W20@diff.ravel()
   assert np.max(np.abs(net-(gain-loss)))<1e-6
   assert abs(net[:-1].sum()-net[-1])<1e-5
   max_res=max(max_res,float(np.max(np.abs(net-(gain-loss)))));count+=len(net)
   for j,n in enumerate(names):changes.append(dict(scenario=scenario,start=y0,end=y1,subregion=n,region=units[j][2] if j<17 else 'National',class_code=k,land_class=label,net_ha=net[j],gross_gain_ha=gain[j],gross_loss_ha=loss[j],net_boundary20_ha=net20[j]))
for f,rows in [('Zhang_full_domain_stocks.csv',stocks),('Zhang_full_domain_changes.csv',changes)]:
 with (ROOT/f).open('w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print('Verified',count,'stock/gain/loss regional balances; max residual ha',max_res,'national full area ha',W.sum(axis=1).A.ravel()[-1])
