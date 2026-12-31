from pathlib import Path
import numpy as np,csv,math
from osgeo import gdal,ogr,osr
from scipy.sparse import csr_matrix
from pyproj import CRS,Transformer
gdal.UseExceptions();ogr.UseExceptions()
ROOT=Path(__file__).parent; F=ROOT/'final_chen'; I=ROOT/'Uganda_Climate_Services/inputs'; C=ROOT/'chen_pilot'; G=ROOT/'all_five_update'
(F/'Repository_Data_Code').mkdir(parents=True,exist_ok=True)
A=np.load(C/'Chen_native_windows.npz');gt=tuple(A['gt']);ny,nx=A['Baseline_2015'].shape
source=ogr.Open(str(I/'UBOS_2024_subregions.gpkg'));ly=source.GetLayerByName('subregions_analysis')
units=sorted([(f['code'],f['subregion'],f['region'],f.GetGeometryRef().Clone()) for f in ly]);names=[u[1] for u in units]+['Uganda']
d=gdal.Open(str(C/'global_LULC_2015.tif'));srs=d.GetSpatialRef();srs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
src=ly.GetSpatialRef().Clone();src.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
tr=osr.CoordinateTransformation(src,srs)
regions=[]
for code,n,r,geom in units:geom.Transform(tr);regions.append((code,n,r,geom))
v=ogr.GetDriverByName('Memory').CreateDataSource('');vl=v.CreateLayer('area',srs,ogr.wkbMultiPolygon);vl.CreateField(ogr.FieldDefn('label',ogr.OFTInteger))
for i,(_,_,_,geo) in enumerate(regions):
 f=ogr.Feature(vl.GetLayerDefn());f['label']=i+1;f.SetGeometry(geo);vl.CreateFeature(f)
gd=gdal.Open(str(I/'GLWD_main_class.tif'));gm=gdal.Open(str(I/'GLWD_main_class_50pct.tif'));gg=gd.GetGeoTransform()
assert gg==gm.GetGeoTransform()
wet=[(ds.ReadAsArray()>=8)&(ds.ReadAsArray()<=32) for ds in [gd,gm]]
to_geo=Transformer.from_crs(CRS.from_wkt(srs.ExportToWkt()),4326,always_xy=True)
def weights(n):
 r=gdal.GetDriverByName('MEM').Create('',nx*n,ny*n,1,gdal.GDT_Byte);r.SetGeoTransform((gt[0],gt[1]/n,0,gt[3],0,gt[5]/n));r.SetProjection(srs.ExportToWkt());gdal.RasterizeLayer(r,[1],vl,options=['ATTRIBUTE=label'])
 # CEA transformation is separable in x and y. Match subcell centers to native GLWD cells.
 x=gt[0]+(np.arange(nx*n)+.5)*gt[1]/n;y=gt[3]+(np.arange(ny*n)+.5)*gt[5]/n
 lon,_=to_geo.transform(x,np.full_like(x,gt[3]));_,lat=to_geo.transform(np.full_like(y,gt[0]),y)
 ix=np.floor((lon-gg[0])/gg[1]).astype(int);iy=np.floor((lat-gg[3])/gg[5]).astype(int)
 assert (ix.min()>=0 and ix.max()<gd.RasterXSize and iy.min()>=0 and iy.max()<gd.RasterYSize)
 w=np.zeros((3,17,ny,nx),np.float64)
 for j in range(0,ny,24):
  h=min(ny-j,24);a=r.ReadAsArray(0,j*n,nx*n,h*n).reshape(h,n,nx,n)
  z=[k[np.ix_(iy[j*n:(j+h)*n],ix)].reshape(h,n,nx,n) for k in wet]
  for i in range(17):
   inside=a==i+1
   w[0,i,j:j+h]=inside.sum(axis=(1,3))*100/n**2
   for k in range(2):w[k+1,i,j:j+h]=(inside&z[k]).sum(axis=(1,3))*100/n**2
 for k in range(3):assert (w[k]>=0).all()
 assert np.all(w[1:]<=w[0])
 return [csr_matrix(np.vstack((p.reshape(17,-1),p.reshape(17,-1).sum(axis=0)))) for p in w]
w=weights(10);w20=weights(20)
SC=['SSP1_RCP26','SSP2_RCP45','SSP3_RCP70','SSP4_RCP60','SSP5_RCP85']
def rg(j):return units[j][2] if j<17 else 'National'
out=[];ref=[];persist=[];raw={}
for j,n in enumerate(names):
 ref.append(dict(subregion=n,region=rg(j),fixed_Chen_water_ha=(w[0]@(A['Baseline_2015']==1).ravel())[j],dominant_GLWD_ha=w[1].sum(axis=1).A.ravel()[j],majority_GLWD_ha=w[2].sum(axis=1).A.ravel()[j]))
for y0,y1 in [(2020,2050),(2030,2050),(2020,2100)]:
 for sc in SC+['SSP4_RCP34']:
  x=A[f'{sc}_{y0}'];y=A[f'{sc}_{y1}'];gain=(x!=5)&(y==5)
  b=[q@gain.ravel() for q in w];b20=[q@gain.ravel() for q in w20]
  for j,n in enumerate(names):
   assert b[1][j]<=b[0][j]+1e-8 and b[2][j]<=b[0][j]+1e-8
   out.append(dict(scenario=sc,start=y0,end=y1,subregion=n,region=rg(j),cropland_gain_ha=b[0][j],overlap_dominant_ha=b[1][j],overlap_majority_ha=b[2][j],overlap_dominant_20_ha=b20[1][j],overlap_majority_20_ha=b20[2][j]))
 for origin,label in [(None,'All gross cropland gain'),(2,'Forest/shrubland to cropland'),(3,'Grassland/pasture to cropland')]:
  k=sum(((A[f'{s}_{y0}']!=5) if origin is None else (A[f'{s}_{y0}']==origin))&(A[f'{s}_{y1}']==5) for s in SC)
  assert k.min()==0 and k.max()<=5
  raw[f'{y0}_{y1}_{label}']=k
  b=[w[0]@(k==i).ravel() for i in range(6)]
  assert np.max(abs(np.sum(b,axis=0)-w[0].sum(axis=1).A.ravel()))<1e-7
  for i in range(6):
   for j,n in enumerate(names):persist.append(dict(start=y0,end=y1,transition=label,scenario_count=i,subregion=n,region=rg(j),area_ha=b[i][j]))
for nm,rows in [('Wetland_reference.csv',ref),('Chen_cropland_wetland_overlap.csv',out),('Chen_transition_agreement.csv',persist)]:
 with (F/'Repository_Data_Code'/nm).open('w',newline='') as h:
  dw=csv.DictWriter(h,fieldnames=rows[0]);dw.writeheader();dw.writerows(rows)
np.savez_compressed(F/'map_intermediates.npz',**raw,boundary=(w[0].sum(axis=0).A.ravel().reshape(ny,nx)>0),gt=gt)
print('Wetland reference and agreement area computed; max wetland overlap boundary sensitivity ha', max(max(abs(r['overlap_dominant_ha']-r['overlap_dominant_20_ha']),abs(r['overlap_majority_ha']-r['overlap_majority_20_ha'])) for r in out))
