#!/usr/bin/env python3
"""Construct the disjoint fixed UBOS census subregion geography."""
from pathlib import Path
import json,csv,re,hashlib
from osgeo import ogr,osr
ogr.UseExceptions();osr.UseExceptions()
ROOT=Path(__file__).resolve().parent;S=ROOT/'sources';I=ROOT/'inputs';Q=ROOT/'qa';T=ROOT/'tables'
def sr(e):
 s=osr.SpatialReference();s.ImportFromEPSG(e);s.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER);return s
LL=sr(4326);EQ=sr(6933);ct=osr.CoordinateTransformation(LL,EQ)
def area(g):
 h=g.Clone();h.Transform(ct);return h.GetArea()/1e6
def good(g):
 if not g.IsValid():g=g.MakeValid()
 if g.GetGeometryName()=='GEOMETRYCOLLECTION':
  p=ogr.Geometry(ogr.wkbMultiPolygon)
  for q in g:
   if q.GetGeometryName()=='POLYGON':p.AddGeometry(q)
   elif q.GetGeometryName()=='MULTIPOLYGON':
    for r in q:p.AddGeometry(r)
  g=p
 return ogr.ForceToMultiPolygon(g)
for directory in (I,Q): directory.mkdir(exist_ok=True)
expected_hash=json.loads((Q/'boundary_QA.json').read_text())['source_sha256']
assert hashlib.sha256((S/'UBOS_2024_subregions_response.json').read_bytes()).hexdigest()==expected_hash, 'Source geography snapshot differs; obtain the exact archived version before continuing.'
geof=json.load(open(S/'UBOS_2024_subregions_response.json'))['geojson']['features'];assert len(geof)==17
expected={'11':'Buganda','12':'Kampala','21':'Busoga','22':'Bugisu','23':'Bukedi','24':'Teso','25':'Sebei','31':'Acholi','32':'Lango','33':'Madi','34':'West Nile','35':'Karamoja','41':'Ankole','42':'Kigezi','43':'Bunyoro','44':'Tooro','45':'Rwenzori'}
groups={'1':'Central','2':'Eastern','3':'Northern','4':'Western'}
records=[]
for f in geof:
 code=f['properties']['RCode'];name=f['properties']['Subregion'];assert name.lower()==expected[code].lower()
 g=good(ogr.CreateGeometryFromJson(json.dumps(f['geometry'])));assert g.IsValid()
 records.append((code,expected[code],groups[code[0]],g))
records.sort(key=lambda t:t[0])
p=I/'UBOS_2024_subregions.gpkg';drv=ogr.GetDriverByName('GPKG')
if p.exists():drv.DeleteDataSource(str(p))
out=drv.CreateDataSource(str(p));layers={}
for nm in ['ubos_source_subregions','subregions_analysis']:
 l=out.CreateLayer(nm,LL,ogr.wkbMultiPolygon)
 for k,t in [('code',ogr.OFTString),('subregion',ogr.OFTString),('region',ogr.OFTString),('area_km2',ogr.OFTReal),('source_area_km2',ogr.OFTReal),('overlap_removed_km2',ogr.OFTReal)]:l.CreateField(ogr.FieldDefn(k,t))
 layers[nm]=l
def write(layer,c,n,r,g,a0,rem):
 f=ogr.Feature(layer.GetLayerDefn());f['code']=c;f['subregion']=n;f['region']=r;f['area_km2']=area(g);f['source_area_km2']=a0;f['overlap_removed_km2']=rem;f.SetGeometry(g);layer.CreateFeature(f)
acc=None;qa=[]
for c,n,r,g in records:
 a0=area(g);write(layers['ubos_source_subregions'],c,n,r,g,a0,0)
 # Official vectors have small overlaps at district edges. Establish a deterministic
 # disjoint partition of their union, assigning overlaps to the ascending UBOS code.
 h=good(g.Clone() if acc is None else g.Difference(acc));a=area(h);assert a>0
 write(layers['subregions_analysis'],c,n,r,h,a0,a0-a)
 qa.append(dict(code=c,subregion=n,region=r,source_area_km2=a0,analysis_area_km2=a,overlap_removed_km2=a0-a))
 acc=good(g.Clone() if acc is None else acc.Union(g))
l=out.CreateLayer('national_union',LL,ogr.wkbMultiPolygon);f=ogr.Feature(l.GetLayerDefn());f.SetGeometry(acc);l.CreateFeature(f)
out=None
tot=sum(x['source_area_km2'] for x in qa);actual=sum(x['analysis_area_km2'] for x in qa)
assert abs(actual-area(acc))<.001
res={'source_url':'https://statistics.ubos.org/nphc/api/get_geospatial_data.php?level=subregion&indicator=population_total','source_17_subregions':len(qa),'source_union_area_km2':area(acc),'source_summed_area_km2':tot,'analysis_partition_area_km2':actual,'overlap_removed_km2':tot-actual,'partition_rule':'ascending UBOS RCode; overlapping slivers allocated once; original polygons preserved','per_subregion':qa,'source_sha256':hashlib.sha256((S/'UBOS_2024_subregions_response.json').read_bytes()).hexdigest()}
(Q/'boundary_QA.json').write_text(json.dumps(res,indent=2));print('17 units, source union km²',actual,'overlap corrected',tot-actual)
