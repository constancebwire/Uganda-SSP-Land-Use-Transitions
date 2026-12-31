#!/usr/bin/env python3
"""Compare model-specific broad endpoint classes on the same geographic
support; test Zhang urban area on its own native grid rather than resampling
to the Woodman grid. Models are not harmonized beyond broad labels."""
from pathlib import Path
import numpy as np,csv,hashlib
from osgeo import gdal,ogr,osr
from scipy import sparse
from pyproj import Geod,Transformer
R=Path(__file__).resolve().parent;A=R/'audit';I=R/'inputs'
gdal.UseExceptions();ogr.UseExceptions()
cpaths=sorted(I.glob('Woodman*country-f*.tif'));base=gdal.Open(str(cpaths[0]));zhds=gdal.Open(str(I/'Zhang_history_2020.tif'));geod=Geod(ellps='WGS84')
ll=osr.SpatialReference();ll.ImportFromEPSG(4326);ll.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
source=ogr.Open(str(I/'UBOS_2024_subregions.gpkg'));ly=source.GetLayerByName('subregions_analysis')
units=sorted([(f['code'],f['subregion'],f.GetGeometryRef().Clone()) for f in ly]);names=[u[1] for u in units]+['Uganda']
def geometry_weights(ds):
 gt=ds.GetGeoTransform();nx,ny=ds.RasterXSize,ds.RasterYSize;n=10
 mapcrs=osr.SpatialReference();mapcrs.ImportFromWkt(ds.GetProjection());mapcrs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
 ct=osr.CoordinateTransformation(ll,mapcrs)
 d=gdal.GetDriverByName('MEM').Create('',nx*n,ny*n,1,gdal.GDT_Byte);d.SetGeoTransform((gt[0],gt[1]/n,0,gt[3],0,gt[5]/n));d.SetProjection(mapcrs.ExportToWkt())
 v=ogr.GetDriverByName('Memory').CreateDataSource('');vl=v.CreateLayer('area',mapcrs,ogr.wkbMultiPolygon);vl.CreateField(ogr.FieldDefn('label',ogr.OFTInteger))
 for i,(_,_,geo) in enumerate(units):
  g=geo.Clone();g.Transform(ct);f=ogr.Feature(vl.GetLayerDefn());f['label']=i+1;f.SetGeometry(g);vl.CreateFeature(f)
 gdal.RasterizeLayer(d,[1],vl,options=['ATTRIBUTE=label'])
 a=d.ReadAsArray()
 transform=Transformer.from_crs(mapcrs.ExportToWkt(),'EPSG:4326',always_xy=True)
 row=[]
 for y in range(ny):
  t=gt[3]+y*gt[5];b=t+gt[5];x=gt[0];xx=x+gt[1]
  lons,lats=transform.transform([x,xx,xx,x],[t,t,b,b]);row.append(abs(geod.polygon_area_perimeter(lons,lats)[0])/1e4)
 ha=np.broadcast_to(np.array(row)[:,None],(ny,nx));weights=[((a==i+1).reshape(ny,n,nx,n).mean(axis=(1,3))*ha).ravel() for i in range(17)];weights.append(np.sum(weights,axis=0))
 return sparse.csr_matrix(np.array(weights))
def warp(src,target):
 gt=target.GetGeoTransform();w,s,e,n=gt[0],gt[3]+target.RasterYSize*gt[5],gt[0]+target.RasterXSize*gt[1],gt[3]
 return gdal.Warp('',src,format='MEM',dstSRS=target.GetProjection(),outputBounds=(w,s,e,n),width=target.RasterXSize,height=target.RasterYSize,resampleAlg='near',dstNodata=0,outputType=gdal.GDT_UInt16,errorThreshold=0).ReadAsArray()
def save(n,rows):
 with open(A/n,'w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
W=geometry_weights(base);Z=geometry_weights(zhds)
basew=base.GetRasterBand(11).ReadAsArray();land=np.isin(basew,[11,22,33,441,442,55,66])
# Extract Woodman 2020 as an in-memory single-band image for warp.
d=gdal.GetDriverByName('MEM').Create('',base.RasterXSize,base.RasterYSize,1,gdal.GDT_UInt16);d.SetGeoTransform(base.GetGeoTransform());d.SetProjection(base.GetProjection());d.GetRasterBand(1).WriteArray(basew)
landz=np.isin(warp(d,zhds),[11,22,33,441,442,55,66])
z0=zhds.ReadAsArray();zbase=warp(str(I/'Zhang_history_2020.tif'),base)
zold=list(csv.DictReader(open(R/'tables'/'Zhang_urban_supplement.csv')))
zindex={(r['subregion'],int(r['scenario']),int(r['start']),int(r['end'])):r for r in zold if r['wetland_reference']=='dominant'}
def value(W,x):return np.asarray(W@x.ravel().astype(float)).ravel()
broad=[];native=[]
for s,f in enumerate(['26','45','70','34','85'],1):
 ds=gdal.Open(str(cpaths[s-1]))
 for y in (2030,2050,2100):
  p=I/f'Zhang_ssp{s}_{f}_{y}.tif';src=gdal.Open(str(p))
  assert src.GetGeoTransform()==zhds.GetGeoTransform() and src.RasterXSize==zhds.RasterXSize and src.RasterYSize==zhds.RasterYSize
  zr=src.ReadAsArray();z=warp(str(p),base);w=ds.GetRasterBand(y-2009).ReadAsArray();support=land&np.isin(zbase,[1,2,3,4,5])&np.isin(z,[1,2,3,4,5]);support_area=value(W,support)
  for cls,cc,zz in [('Cropland',[22],1),('Forest',[441,442],2),('Urban',[11],4)]:
   for model,ref,cur,codes in [('Woodman',basew,w,cc),('Zhang',zbase,z,[zz])]:
    b0=value(W,support&np.isin(ref,codes));be=value(W,support&np.isin(cur,codes))
    for j,nm in enumerate(names):
     broad.append(dict(subregion=nm,scenario=s,model=model,forcing=(f if model=='Zhang' else ['26','45','70','60','85'][s-1]),start=2020,end=y,broad_class=cls,common_terrestrial_area_ha=support_area[j],initial_area_ha=b0[j],final_area_ha=be[j],net_change_ha=be[j]-b0[j],pct_change_from_own_2020=100*(be[j]-b0[j])/b0[j] if b0[j]>0 else ''))
  ug=landz&np.isin(z0,[1,2,3,5])&(zr==4);cg=ug&(z0==1)
  ugv,cgv=value(Z,ug),value(Z,cg)
  for i,n in enumerate(names):
   old=zindex[n,s,2020,y]
   for tag,arr,field in [('new_urban',ugv,'projected_new_urban_footprint_ha'),('crop_to_urban',cgv,'cropland_to_urban_endpoint_ha')]:
    rv=float(old[field]);nv=float(arr[i]);native.append(dict(subregion=n,scenario=s,end=y,indicator=tag,original_common_grid_ha=rv,native_grid_sensitivity_ha=nv,difference_ha=nv-rv,relative_difference_pct=100*(nv-rv)/rv if rv>0 else ''))
save('paired_model_common_support.csv',broad);save('Zhang_native_grid_urban_sensitivity.csv',native)
print('COMPLETE',len(broad),len(native),flush=True)
