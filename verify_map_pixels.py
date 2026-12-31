#!/usr/bin/env python3
"""Check displayed raster maps pixel-by-pixel against the source class sequences."""
from pathlib import Path
import numpy as np,json
from osgeo import gdal,osr,ogr
gdal.UseExceptions();ogr.UseExceptions()
R=Path(__file__).resolve().parent
I=R/'inputs'; A=R/'analysis'
s1=gdal.Open(str(next(I.glob('Woodman_SSP1_*country-f*.tif'))))
gt=s1.GetGeoTransform(); shape=(s1.RasterYSize,s1.RasterXSize); ny,nx=shape; proj=s1.GetProjection()
sr=osr.SpatialReference(wkt=proj); sr.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
bounds=(gt[0],gt[3]+ny*gt[5],gt[0]+nx*gt[1],gt[3])
C=[11,22,33,441,442,55,66]; hist=s1.GetRasterBand(11).ReadAsArray();land=np.isin(hist,C)
def openmap(n):
 d=gdal.Open(str(A/n)); assert (d.RasterYSize,d.RasterXSize)==shape and d.GetGeoTransform()==gt
 ns=osr.SpatialReference(wkt=d.GetProjection());ns.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER);assert sr.IsSame(ns)
 return d.ReadAsArray()
nf=openmap('national_fraction.tif')
assert np.min(nf)>=0 and np.max(nf)<=1.00001
inside=nf>0
# Independently recreate full national geometry raster fraction (unmasked, includes model water).
b=ogr.Open(str(I/'UBOS_2024_subregions.gpkg'));u=b.GetLayerByName('national_union');assert u.GetFeatureCount()==1
m=gdal.GetDriverByName('MEM').Create('',nx*10,ny*10,1,gdal.GDT_Byte)
m.SetGeoTransform((gt[0],gt[1]/10,0,gt[3],0,gt[5]/10));m.SetProjection(proj)
gdal.RasterizeLayer(m,[1],u,burn_values=[1])
exact=m.ReadAsArray().reshape(ny,10,nx,10).mean(axis=(1,3))
assert np.max(np.abs(exact-nf))<1e-6
report=[]
def chk(name,expected):
 a=openmap(name)
 n=int(np.count_nonzero(a!=expected))
 report.append({'file':name,'pixels':int(a.size),'mismatching_pixels':n,'class_values':list(map(int,np.unique(a)))})
 assert n==0,(name,n)
for y in (2010,2020):chk(f'woodman_historical_{y}.tif',np.where(inside,s1.GetRasterBand(y-2009).ReadAsArray(),0))

def change(a,b):
 valid=np.isin(a,C)&np.isin(b,C)
 # Explicit category priority, mutually exclusive.
 out=np.select([(a==77)&(b==77),valid&(a==b),valid&(a!=b)&(b==22)&np.isin(a,[441,442]),valid&(a!=b)&(b==22),valid&(a!=b)&(a==22),valid&(a==442)&(b==441),valid&(a!=b)&(b==441),valid&(a!=b)&(a==442),valid&(a!=b)],[2,1,4,3,5,6,7,8,9],default=0)
 return out.astype(np.uint8)
h0=np.where(inside,s1.GetRasterBand(1).ReadAsArray(),0);h20=np.where(inside,hist,0)
chk('woodman_endpoint_change_historical_2010_2020.tif',change(h0,h20))
for s in range(1,6):
 d=gdal.Open(str(next(I.glob(f'Woodman_SSP{s}_*country-f*.tif')))); assert d.RasterCount==91
 for y in (2030,2050,2100):
  a=d.GetRasterBand(y-2009).ReadAsArray();chk(f'woodman_SSP{s}_{y}.tif',np.where(inside,a,0))
  if y==2050:chk(f'woodman_endpoint_change_SSP{s}_2020_2050.tif',change(h20,np.where(inside,a,0)))
 f=np.zeros(shape,bool);c=np.zeros(shape,bool);prev=d.GetRasterBand(11).ReadAsArray()
 for y in range(2021,2101):
  a=d.GetRasterBand(y-2009).ReadAsArray();f|=np.isin(prev,[441,442])&(a==22);c|=(prev!=22)&(a==22);prev=a
  if y in (2050,2100):
   chk(f'woodman_SSP{s}_unique_forest_to_crop_{y}.tif',np.where(land&inside,1+f.astype(np.uint8),0))
   chk(f'woodman_SSP{s}_unique_crop_gain_{y}.tif',np.where(land&inside,1+c.astype(np.uint8),0))
 if s in (1,2,5):
  x=d.ReadAsArray()[10:41]
  z=gdal.Open(str(next((R/'audit/global_f_inputs').glob(f'Woodman_SSP{s}_*global-f*.tif')))).ReadAsArray()[10:41]
  p=np.any(np.isin(x[:-1],[441,442])&(x[1:]==22),axis=0)&land&inside
  q=np.any(np.isin(z[:-1],[441,442])&(z[1:]==22),axis=0)&land&inside
  chk(f'forest_to_crop_parameter_overlap_SSP{s}_2050.tif',np.select([p&q,p&~q,q&~p,land&inside,(hist==77)&inside],[5,3,4,1,2],default=0))
def zw(name):return gdal.Warp('',str(I/name),format='MEM',dstSRS=proj,outputBounds=bounds,width=nx,height=ny,resampleAlg='near',dstNodata=0,outputType=gdal.GDT_Byte,errorThreshold=0).ReadAsArray()
zb=zw('Zhang_history_2020.tif')
for s,forcing in [(1,'26'),(2,'45'),(3,'70'),(4,'34'),(5,'85')]:
 for y in (2050,2100):
  a=zw(f'Zhang_ssp{s}_{forcing}_{y}.tif')
  e=(zb>0)&(~np.isin(zb,[4,6]))&(a==4)
  chk(f'zhang_SSP{s}_urban_gain_{y}.tif',np.where(inside&land,1+e.astype(np.uint8),0))
rep={'native_grid_shape':shape,'geotransform':gt,'crs':'EPSG:4326','national_fraction_max_absolute_difference':float(np.max(np.abs(exact-nf))),'raster_checks':report,'matched_raster_count':len(report),'mismatched_pixels':sum(r['mismatching_pixels'] for r in report),'interpretation':'Computational and cartographic consistency with model inputs, not local ground-truth or predictive validation.'}
(R/'audit/map_pixel_verification.json').write_text(json.dumps(rep,indent=2))
print('Matched raster count',len(report),'pixel comparisons',sum(r['pixels'] for r in report),'mismatching pixels',rep['mismatched_pixels'])
