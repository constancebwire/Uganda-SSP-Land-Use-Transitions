"""Verify a published Zhang raster and crop its native Uganda window."""
from pathlib import Path
import json,sys,hashlib
from osgeo import gdal
gdal.UseExceptions()
ROOT=Path(__file__).resolve().parent
f=Path(sys.argv[1]);meta={x['name']:x for x in json.load(open(ROOT/'sources/Zhang_Figshare_Metadata.json'))['files']}[f.name]
h=hashlib.md5();sha=hashlib.sha256()
with f.open('rb') as z:
 while b:=z.read(1048576):h.update(b);sha.update(b)
assert f.stat().st_size==meta['size'] and h.hexdigest()==meta['computed_md5'],(f.name,h.hexdigest(),meta['computed_md5'])
dest=ROOT/'inputs'/('Zhang_'+f.name)
d=gdal.Translate(str(dest),str(f),projWin=[29.4,4.4,35.2,-1.6],projWinSRS='EPSG:4326',format='GTiff',creationOptions=['TILED=YES','COMPRESS=DEFLATE'])
import numpy as np
vals=np.unique(d.ReadAsArray());assert set(vals).issubset(set(range(1,7))),vals
d.FlushCache();d=None;d=gdal.Open(str(dest))
rec=dict(file=f.name,published_file_id=meta['id'],original_bytes=f.stat().st_size,original_md5=h.hexdigest(),original_sha256=sha.hexdigest(),regional_sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),native_window_geotransform=d.GetGeoTransform(),dimensions=[d.RasterXSize,d.RasterYSize],codes=list(map(int,vals)))
(ROOT/'qa'/('zhang_'+f.stem+'.json')).write_text(json.dumps(rec,indent=2));d=None
print(f.name,rec['original_md5'],dest.stat().st_size,flush=True)
