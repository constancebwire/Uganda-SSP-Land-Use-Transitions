"""Retrieve and verify native-grid GLWD dominant and majority aquatic reference windows."""
from pathlib import Path
import json,hashlib
from osgeo import gdal
import numpy as np
gdal.UseExceptions();gdal.SetConfigOption('GDAL_HTTP_USERAGENT','Mozilla/5.0');gdal.SetConfigOption('GDAL_DISABLE_READDIR_ON_OPEN','EMPTY_DIR');gdal.SetConfigOption('CPL_VSIL_CURL_ALLOWED_EXTENSIONS','.tif')
ROOT=Path(__file__).parent
base='https://ihp-wins.unesco.org/dataset/031e81aa-6d82-4f2b-b1cb-2d96216b8875/resource/'
urls={'GLWD_main_class.tif':base+'5704b709-d032-49e0-a611-7bbaf93c7cea/download/glwd_v2_0_main_class_cog.tif','GLWD_main_class_50pct.tif':base+'6083fc46-5765-45ba-83ae-31f9af56c089/download/glwd_v2_0_main_class_50pct_cog.tif'}
rows=[]
for n,u in urls.items():
 ds=gdal.Open('/vsicurl/'+u)
 p=ROOT/'inputs'/n;d=gdal.Translate(str(p),ds,projWin=[29.35,4.45,35.25,-1.65],creationOptions=['TILED=YES','COMPRESS=DEFLATE'])
 a=d.ReadAsArray();d.FlushCache();d=None;dd=gdal.Open(str(p))
 b=gdal.Translate('',ds,format='MEM',projWin=[29.35,4.45,35.25,-1.65]).ReadAsArray();assert np.array_equal(a,b)
 row=dict(file=n,source_url=u,source_geotransform=ds.GetGeoTransform(),regional_geotransform=dd.GetGeoTransform(),dimensions=list(a.shape),exact_pixel_match=True,sha256=hashlib.sha256(p.read_bytes()).hexdigest());rows.append(row);print(row,flush=True)
(ROOT/'qa/GLWD_window_QA.json').write_text(json.dumps(rows,indent=2))
