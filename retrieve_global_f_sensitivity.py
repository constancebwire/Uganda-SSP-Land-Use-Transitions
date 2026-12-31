#!/usr/bin/env python3
"""Extract a native Uganda window from the five official Woodman multiband BigTIFFs.
Byte ranges are verified against Content-Range; only requested row strips and
TIFF metadata are materialised. The sparse global container is temporary and
never treated as a complete downloaded file.
"""
from pathlib import Path
import urllib.request,struct,json,hashlib,time,concurrent.futures,os
from osgeo import gdal
import numpy as np
gdal.UseExceptions();gdal.SetCacheMax(512*1024*1024)
ROOT=Path(__file__).resolve().parent
S=ROOT/'sources';I=ROOT/'audit'/'global_f_inputs';Q=ROOT/'audit'/'global_f_qa';tmp=ROOT/'audit'/'raw_global_f';[x.mkdir(exist_ok=True) for x in (I,Q,tmp)]
meta=json.load(open(S/'woodman_zenodo_metadata.json'));fl={x['key']:x for x in meta['files']}
base='https://zenodo.org/records/15017066/files/'
UA='Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 Chrome/131.0.0.0 Safari/537.36'
# Source extents (-180,+90) and 0.01-degree native grid documented by GDAL.
x0,y0,nx,ny=20940,8560,580,600
years=list(range(2010,2101));bands=[y-1959 for y in years]
def rangefetch(url,a,b,total):
 for k in range(5):
  try:
   req=urllib.request.Request(url,headers={'User-Agent':UA,'Accept':'*/*','Range':f'bytes={a}-{b}'})
   with urllib.request.urlopen(req,timeout=100) as r:
    assert r.status==206 and r.headers.get('Content-Range')==f'bytes {a}-{b}/{total}',(r.status,r.headers.get('Content-Range'),a,b)
    data=r.read()
   assert len(data)==b-a+1,(len(data),a,b)
   return data
  except Exception as e:
   print('retry',k,a,b,str(e),flush=True);time.sleep(2**k)
 raise RuntimeError(f'Range failed: {a}–{b}')
def run(s,pair):
 name=f'SSP{s}_RCP{pair}_global-f.tif';url=base+name;total=int(fl[name]['size'])
 p=tmp/name;dest=I/f'Woodman_SSP{s}_RCP{pair}_global-f_Uganda_2010_2100.tif'
 print('starting',name,flush=True)
 header=rangefetch(url,0,65535,total)
 assert header[:4]==b'II+\x00' and struct.unpack_from('<H',header,4)[0]==8
 ifd=struct.unpack_from('<Q',header,8)[0];tail=rangefetch(url,ifd,total-1,total)
 n=struct.unpack_from('<Q',tail,0)[0];tags={}
 for j in range(n):
  t,typ,num,value=struct.unpack_from('<HHQQ',tail,8+j*20);tags[t]=(typ,num,value)
 assert tags[256][2]==36000 and tags[257][2]==18000 and tags[277][2]==141 and tags[278][2]==1 and tags[284][2]==1
 assert tags[273][0]==16 and tags[279][0]==4
 offsets=np.frombuffer(tail,dtype='<u8',offset=tags[273][2]-ifd,count=18000)
 counts=np.frombuffer(tail,dtype='<u4',offset=tags[279][2]-ifd,count=18000)
 # All compressed pixel-interleaved scanlines needed by the complete native window.
 lo=int(offsets[y0:y0+ny].min());hi=int((offsets[y0:y0+ny]+counts[y0:y0+ny]).max())-1
 assert 0<lo<hi<ifd
 print(name,'window strip bytes',hi-lo+1,'metadata bytes',len(tail),flush=True)
 hashes=[{'start':0,'end':65535,'sha256':hashlib.sha256(header).hexdigest()},{'start':ifd,'end':total-1,'sha256':hashlib.sha256(tail).hexdigest()}]
 # Reuse completed byte-range containers from interrupted post-extraction validation.
 # Existing containers were written only after verified 206 responses, before cropping.
 if p.exists():
  with p.open('rb') as f:
   assert f.read(len(header))==header
   f.seek(ifd);assert f.read(len(tail))==tail
   for a in range(lo,hi+1,8*1024*1024):
    b=min(a+8*1024*1024-1,hi);f.seek(a);raw=f.read(b-a+1)
    assert len(raw)==b-a+1 and any(raw)
    hashes.append({'start':a,'end':b,'sha256':hashlib.sha256(raw).hexdigest()})
 else:
  with p.open('wb') as f:
   f.truncate(total);f.write(header);f.seek(ifd);f.write(tail)
   for a in range(lo,hi+1,8*1024*1024):
    b=min(a+8*1024*1024-1,hi);raw=rangefetch(url,a,b,total)
    hashes.append({'start':a,'end':b,'sha256':hashlib.sha256(raw).hexdigest()})
    f.seek(a);f.write(raw)
 ds=gdal.Open(str(p))
 assert ds.RasterXSize==36000 and ds.RasterYSize==18000 and ds.RasterCount==141
 assert all(ds.GetRasterBand(b).GetDescription()==str(y) for b,y in zip(bands,years))
 gt=ds.GetGeoTransform()
 assert gt[0]+x0*gt[1]<29.5734 and gt[0]+(x0+nx)*gt[1]>35.0333 and gt[3]+y0*gt[5]>4.2314 and gt[3]+(y0+ny)*gt[5]<-1.4815
 # Read all annual bands together rather than repeatedly decoding pixel-interleaved strips.
 arr=np.empty((91,ny,nx),np.uint16);nan_count=0;codes=set()
 for y in range(0,ny,20):
  a=ds.ReadAsArray(x0,y0+y,nx,min(20,ny-y),band_list=bands)
  valid=np.isfinite(a);vals=np.unique(a[valid])
  assert set(vals).issubset({0,11,22,33,441,442,55,66,77}),vals
  codes.update(map(int,vals));nan_count+=int((~valid).sum())
  arr[:,y:y+a.shape[1],:]=np.where(valid,a,65535).astype(np.uint16)
 print('decoded all 91 bands',name,flush=True)
 if dest.exists():dest.unlink()
 d=gdal.GetDriverByName('GTiff').Create(str(dest),nx,ny,91,gdal.GDT_UInt16,options=['TILED=YES','COMPRESS=DEFLATE','PREDICTOR=2','INTERLEAVE=BAND'])
 wgt=(gt[0]+x0*gt[1],gt[1],0,gt[3]+y0*gt[5],0,gt[5]);d.SetGeoTransform(wgt);d.SetProjection(ds.GetProjection())
 for i,y in enumerate(years):
  b=d.GetRasterBand(i+1);b.SetDescription(str(y));b.SetNoDataValue(65535);b.WriteArray(arr[i])
 d.FlushCache();d=None
 # Fetch original compressed strip independently and verify identical bytes.
 row=y0+330;start=int(offsets[row]);stop=start+int(counts[row])-1
 independent=rangefetch(url,start,stop,total)
 with p.open('rb') as f:f.seek(start);assert f.read(len(independent))==independent
 d=gdal.Open(str(dest));assert np.array_equal(d.ReadAsArray(),arr)
 vals=sorted(codes)
 rec={'scenario':s,'forcing':pair,'source_file':name,'source_url':url,'source_file_bytes':total,'publisher_full_md5':fl[name]['checksum'],'full_source_hash_verified':False,'retrieval_method':'verified HTTP byte ranges for all required pixel-interleaved native scanline strips and TIFF metadata; original global file not fully downloaded','source_window':[x0,y0,nx,ny],'source_geotransform':gt,'window_geotransform':d.GetGeoTransform(),'years':years,'valid_class_codes':vals,'nodata_count':nan_count,'regional_nodata':65535,'independent_remote_strip_bytes_match':True,'independent_strip_sha256':hashlib.sha256(independent).hexdigest(),'downloaded_ranges':hashes,'regional_sha256':hashlib.sha256(dest.read_bytes()).hexdigest()}
 d=None;ds=None;p.unlink()
 (Q/f'woodman_SSP{s}_acquisition.json').write_text(json.dumps(rec,indent=2))
 print('complete',s,dest.stat().st_size,rec['regional_sha256'],flush=True)
 return rec
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
  result=list(pool.map(lambda p:run(*p),[(1,'26'),(2,'45'),(3,'70'),(4,'60'),(5,'85')]))
 (Q/'woodman_source_integrity.json').write_text(json.dumps(result,indent=2))
