#!/usr/bin/env python3
"""Compare the source's country and global f parametrizations. Same SSP
LandSyMM demand model; this is spatial allocation sensitivity, not independent
scenario validation. Annual event counters and independent spatial masks."""
from pathlib import Path
import numpy as np,csv,json,hashlib
from osgeo import gdal,ogr,osr
from scipy import sparse
from pyproj import Geod
R=Path(__file__).resolve().parent;A=R/'audit';I=R/'inputs'
gdal.UseExceptions();ogr.UseExceptions()
cpaths=sorted(I.glob('Woodman*country-f*.tif'));gpaths=sorted((A/'global_f_inputs').glob('Woodman*global-f*.tif'))
assert len(cpaths)==5
base=gdal.Open(str(cpaths[0]));gt=base.GetGeoTransform();nx,ny=base.RasterXSize,base.RasterYSize
land=np.isin(base.GetRasterBand(11).ReadAsArray(),[11,22,33,441,442,55,66])
ll=osr.SpatialReference();ll.ImportFromEPSG(4326);ll.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
geod=Geod(ellps='WGS84');row=[]
for y in range(ny):
 top=gt[3]+y*gt[5];bottom=top+gt[5]
 row.append(abs(geod.polygon_area_perimeter([gt[0],gt[0]+gt[1],gt[0]+gt[1],gt[0]],[top,top,bottom,bottom])[0])/10000)
ha=np.broadcast_to(np.array(row)[:,None],(ny,nx));source=ogr.Open(str(I/'UBOS_2024_subregions.gpkg'));ly=source.GetLayerByName('subregions_analysis')
units=sorted([(f['code'],f['subregion'],f.GetGeometryRef().Clone()) for f in ly]);names=[u[1] for u in units]+['Uganda']
# Rasterize with unique feature labels at 10x resolution, then block counts.
n=10;d=gdal.GetDriverByName('MEM').Create('',nx*n,ny*n,1,gdal.GDT_Byte);d.SetGeoTransform((gt[0],gt[1]/n,0,gt[3],0,gt[5]/n));d.SetProjection(ll.ExportToWkt())
v=ogr.GetDriverByName('Memory').CreateDataSource('');vl=v.CreateLayer('area',ll,ogr.wkbMultiPolygon);vl.CreateField(ogr.FieldDefn('label',ogr.OFTInteger))
for i,(_,_,geo) in enumerate(units):
 f=ogr.Feature(vl.GetLayerDefn());f['label']=i+1;f.SetGeometry(geo);vl.CreateFeature(f)
gdal.RasterizeLayer(d,[1],vl,options=['ATTRIBUTE=label'])
a=d.ReadAsArray()
weights=[((a==i+1).reshape(ny,n,nx,n).mean(axis=(1,3))*ha*land).ravel() for i in range(17)]
weights.append(np.sum(weights,axis=0));W=sparse.csr_matrix(np.array(weights));areas=np.asarray(W.sum(1)).ravel()
def val(m): return np.asarray(W@m.ravel().astype(float)).ravel()
def read(p):
 d=gdal.Open(str(p));assert d.GetGeoTransform()==gt and d.RasterCount==91
 assert all(d.GetRasterBand(i+1).GetDescription()==str(2010+i) for i in range(91))
 a=d.ReadAsArray();assert np.isin(a[:,land], [11,22,33,441,442,55,66]).all()
 return a
results=[];overlap=[]
for cp,gp in zip(cpaths,gpaths):
 s=int(cp.name.split('_')[1][-1]);assert f'SSP{s}_' in gp.name
 print('scenario',s,flush=True)
 q=json.load(open(A/'global_f_qa'/f'woodman_SSP{s}_acquisition.json'));assert hashlib.sha256(gp.read_bytes()).hexdigest()==q['regional_sha256']
 c,g=read(cp),read(gp);assert np.array_equal(c[:11],g[:11])
 for y in (2030,2050,2100):
  a,b=c[10: y-2010+1],g[10:y-2010+1]
  masks={}
  for mod,arr in [('country-f',a),('global-f',b)]:
   crop0=(arr[0]==22);crope=(arr[-1]==22)
   cg=np.sum((arr[:-1]!=22)&(arr[1:]==22),axis=0);cl=np.sum((arr[:-1]==22)&(arr[1:]!=22),axis=0)
   fc=np.sum(np.isin(arr[:-1],[441,442])&(arr[1:]==22),axis=0)
   gc,lc,ft=val(cg),val(cl),val(fc);net=val(crope)-val(crop0);h=np.maximum(0,ft-np.maximum(0,net))
   mf=val(arr[-1]==441)-val(arr[0]==441);uf=val(arr[-1]==442)-val(arr[0]==442)
   masks[mod]={'forestcrop':fc>0,'croploss':cl>0,'cropgain':cg>0}
   for i,nm in enumerate(names):
    results.append(dict(subregion=nm,scenario=s,parameterization=mod,start=2020,end=y,crop_gain_event_ha=gc[i],crop_loss_event_ha=lc[i],crop_net_ha=net[i],forest_to_crop_event_ha=ft[i],concealed_event_ha=h[i],managed_forest_net_ha=mf[i],unmanaged_forest_net_ha=uf[i],combined_forest_net_ha=mf[i]+uf[i]))
  for k in masks['country-f']:
   x=masks['country-f'][k];z=masks['global-f'][k]
   joint=val(x&z);un=val(x|z);ac=val(x);ag=val(z)
   for i,nm in enumerate(names):overlap.append(dict(subregion=nm,scenario=s,end=y,indicator=k,country_f_unique_ha=ac[i],global_f_unique_ha=ag[i],intersection_unique_ha=joint[i],union_unique_ha=un[i],jaccard=joint[i]/un[i] if un[i]>0 else ''))
for fn,rows in [('global_f_transition_sensitivity.csv',results),('global_f_footprint_overlap.csv',overlap)]:
 if rows:
  with open(A/fn,'w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print('COMPLETE',len(gpaths),len(results),len(overlap))
