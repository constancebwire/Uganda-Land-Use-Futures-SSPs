from pathlib import Path
import sys, zipfile, hashlib
R=Path(__file__).resolve().parent
S=Path(sys.argv[1])
expected={
'base.zip':'b286efa05038b2cf5b0f6c368773e1e366e0c4a784fd95a4f7a0da151c5770a0',
'ancillary.zip':'2bb8340fc7d2858d92e1d4ce7a6b59c9c917d9a9cd3a5178b93b5875758675b0',
'ssp1.zip':'e69af384c8ba0c3a34d04cc0d850c634e84d781d83e5a8b8670566038eff310d',
'ssp2.zip':'60d25650504677e5503b18be018c5f534934cc68acb35d86635c6b87038bee43',
'ssp3.zip':'928176fc8356bbbe1feb20c10be0204ab5a59a99631aec7b1d9ccacb9022d143',
'ssp4.zip':'75bdb4bd4505ea7215eb952b8e4e2af0cbf0d0790bbf77d12dc93d60b75c61ab',
'ssp5.zip':'228c4484fdf9c9e3500d094f7bdc97ca37a49da9185601a2aa7163eae10a50a0'}
for archive,digest in expected.items():
    p=S/archive
    with p.open('rb') as f: assert hashlib.file_digest(f,'sha256').hexdigest()==digest, archive
    stem=p.stem
    if stem=='base':folder='baseyear-netcdf';files=['urb_frac_2000.nc']
    elif stem=='ancillary':folder='ancillary-layers-geotiff';files=['land_area_km2.tif','land_mask.tif']
    else:folder=stem+'-netcdf';files=[f'{stem}_{year}.nc' for year in (2010,2020,2030,2050,2100)]
    target=R/folder;target.mkdir(exist_ok=True)
    with zipfile.ZipFile(p) as z:
        for name in files:
            match=[f for f in z.namelist() if Path(f).name==name]
            assert len(match)==1,(archive,name,match)
            with z.open(match[0]) as src,(target/name).open('wb') as out:
                while data:=src.read(1024*1024): out.write(data)
    print(archive, 'verified and required members extracted')
