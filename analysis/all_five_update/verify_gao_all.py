from pathlib import Path
import csv,numpy as np
from scipy.sparse import load_npz
from osgeo import gdal
R=Path(__file__).resolve().parent
cache=np.load(R/'fixed_grid.npz');names=list(cache['names']);mask=cache['mask'];w=load_npz(R/'weights_10.npz');w20=load_npz(R/'weights_20.npz')
stocks=list(csv.DictReader(open(R/'Gao_All_SSP_stocks.csv')));changes=list(csv.DictReader(open(R/'Gao_All_SSP_changes.csv')));checks=0;mx=0;boundary=0
def check(a,b):
 global checks,mx
 res=abs(float(a)-float(b));checks+=1;mx=max(mx,res);assert res<1e-6,(a,b,res)
rng=np.random.default_rng(907);valid=np.flatnonzero(mask.ravel()==1);sample=rng.choice(valid,32,replace=False)
xoff,yoff,nx,ny=map(int,cache['window'])
for scen in [f'SSP{x}' for x in range(1,6)]:
 c=np.load(R/f'{scen}_regional_arrays.npz')
 for year in (2000,2010,2020,2030,2050,2100):
  a=c[str(year)].astype(float);assert np.all((a>=0)&(a<=1));assert np.all(a[mask==0]==0)
  if year!=2000:
   ds=gdal.Open(str(R/f'{scen.lower()}-netcdf/{scen.lower()}_{year}.nc'))
   read=ds.ReadAsArray(xoff,yoff,nx,ny)
   assert np.array_equal(read[mask==1],a[mask==1])
   checks+=len(valid)
  select={r['subregion']:r for r in stocks if r['scenario']==(scen if year!=2000 else 'base-year') and int(r['year'])==year}
  for j,n in enumerate(names):
   for ww,col in [(w,'urban_ha'),(w20,'urban_ha_boundary20')]:
    rr=ww.getrow(j);val=np.sum(rr.data*a.ravel()[rr.indices],dtype=np.float64);check(val,select[n][col])
  check(sum(float(select[n]['urban_ha']) for n in names[:-1]),select['Uganda']['urban_ha'])
 for y0,y1 in [(2000,2010),(2010,2020),(2020,2030),(2020,2050),(2030,2050),(2050,2100),(2020,2100)]:
  d=c[str(y1)].astype(float)-c[str(y0)].astype(float)
  select={r['subregion']:r for r in changes if r['scenario']==scen and int(r['start'])==y0 and int(r['end'])==y1}
  for j,n in enumerate(names):
   rr=w.getrow(j);vals=d.ravel()[rr.indices]
   for out,col in [(vals,'net_ha'),(np.maximum(vals,0),'gross_increase_ha'),(np.maximum(-vals,0),'gross_decrease_ha')]:check(np.sum(rr.data*out),select[n][col])
   check(select[n]['net_ha'],float(select[n]['gross_increase_ha'])-float(select[n]['gross_decrease_ha']))
  check(sum(float(select[n]['net_ha']) for n in names[:-1]),select['Uganda']['net_ha'])
  if (y0,y1) in [(2020,2050),(2030,2050)]:
   assert all(float(select[n]['net_ha'])>1 for n in names[:-1])
 print(scen,'all selected years verified')
print('Checks',checks,'max numeric residual ha',mx,'all 85 regional 2020–2050 and 2030–2050 changes >1 ha')
