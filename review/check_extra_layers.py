"""Check 60 layers for alignment and four fractional or auxiliary grids against spatial inputs."""
from pathlib import Path
from osgeo import ogr,gdal
import json,numpy as np,os
D=Path(__file__).resolve().parent;os.chdir(D.parent)
ogr.UseExceptions();gdal.UseExceptions()
q=gdal.Open(str(next(Path('inputs').glob('Woodman*'))))
x,y=q.RasterXSize,q.RasterYSize;l,h,_,t,_,k=q.GetGeoTransform()
grid=list(Path('analysis').glob('*.tif'));assert len(grid)==60
for p in grid:
 z=gdal.Open(str(p))
 assert z.GetGeoTransform()==q.GetGeoTransform() and z.GetSpatialRef().IsSame(q.GetSpatialRef()) and (z.RasterYSize,z.RasterXSize)==(y,x)
v=ogr.Open('inputs/UBOS_2024_subregions.gpkg');s=v.GetLayerByName('subregions_analysis')
assert s.GetFeatureCount()==17
a=gdal.GetDriverByName('MEM').Create('',x*10,y*10);a.SetGeoTransform((l,h/10,0,t,0,k/10));a.SetProjection(q.GetProjection());gdal.RasterizeLayer(a,[1],s,options=['ATTRIBUTE=code'])
u=a.ReadAsArray()
def aggregate(b):return b.reshape(y,10,x,10).mean((1,3))
def get(n):return gdal.Open('analysis/'+n+'.tif').ReadAsArray()
stats={'aligned':len(grid)}
for key,b in [('national_fraction',aggregate(u>0))]:
 stats[key]=float(abs(get(key)-b).max());assert stats[key]<1e-7
labels=sorted(np.unique(u)[1:])
weights=np.array([aggregate(u==c) for c in labels])
winner=np.where(weights.max(0)>0,weights.argmax(0)+1,0);base=get('subregion_dominant_display')
stats['dominant_mismatch']=int((base!=winner).sum());assert not stats['dominant_mismatch']
land=np.isin(q.GetRasterBand(11).ReadAsArray(),[11,22,33,441,442,55,66])
for label,suffix in [('dominant',''),('majority','_50pct')]:
 d=gdal.Open('inputs/GLWD_main_class'+suffix+'.tif')
 left,dx,_,top,_,dy=d.GetGeoTransform();assert d.GetSpatialRef().IsSame(q.GetSpatialRef())
 i=np.floor((t+(np.arange(10*y)+.5)*k/10-top)/dy).astype(int);j=np.floor((l+(np.arange(10*x)+.5)*h/10-left)/dx).astype(int)
 assert i.min()>=0 and i.max()<d.RasterYSize and j.min()>=0 and j.max()<d.RasterXSize
 vals=d.ReadAsArray()[np.ix_(i,j)]
 expected=aggregate((u!=0)&(vals>=8)&(vals<=32))*land
 stats[label]=float(abs(get('wetland_'+label+'_fraction')-expected).max())
 assert stats[label]<1e-7,stats
print(stats);(D/'layers_QC.json').write_text(json.dumps(stats,indent=2))
