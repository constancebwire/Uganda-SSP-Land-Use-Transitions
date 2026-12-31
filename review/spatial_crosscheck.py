"""Verify area-weighted allocation overlap, common support and relative stocks independently of GDAL Warp."""
from pathlib import Path
import csv,os,json
import numpy as np
from osgeo import gdal,ogr
from pyproj import Transformer,Geod
gdal.UseExceptions();ogr.UseExceptions()
D=Path(__file__).resolve().parent;os.chdir(D.parent)
def read(fn):return list(csv.DictReader(open(fn+'.csv')))
def index(fn,ids):return {tuple(r[k] for k in ids.split()):r for r in read(fn)}
J=index('audit/global_f_footprint_overlap','scenario end subregion indicator')
B=index('audit/paired_model_common_support','scenario end subregion model broad_class')
G=index('audit/global_f_transition_sensitivity','scenario end subregion parameterization')
country=sorted(Path('inputs').glob('Woodman*'));globe=sorted(Path('audit/global_f_inputs').glob('Woodman*'))
d=gdal.Open(str(country[0]));x,y=d.RasterXSize,d.RasterYSize;l,dx,_,t,_,dy=d.GetGeoTransform()
b=d.GetRasterBand(11).ReadAsArray();land=np.isin(b,[11,22,33,441,442,55,66])
ds=ogr.Open('inputs/UBOS_2024_subregions.gpkg');layer=ds.GetLayerByName('subregions_analysis')
nms={int(f['code']):f['subregion'] for f in layer}
f=gdal.GetDriverByName('MEM').Create('',10*x,10*y);f.SetProjection(d.GetProjection());f.SetGeoTransform((l,dx/10,0,t,0,dy/10))
gdal.RasterizeLayer(f,[1],layer,options=['ATTRIBUTE=code'])
v=f.ReadAsArray().reshape(y,10,x,10);g=Geod(ellps='WGS84')
area=np.array([abs(g.polygon_area_perimeter([l,l,l+dx,l+dx],[a,a+dy,a+dy,a])[0])/10000 for a in t+dy*np.arange(y)])[:,None]
weights={nm:(v==i).mean((1,3))*area*land for i,nm in nms.items()};weights['Uganda']=sum(weights.values())
def zhang(p):
 z=gdal.Open('inputs/Zhang_'+p+'.tif')
 a,h,_,w,_,k=z.GetGeoTransform();assert h==1000 and k==-1000
 tr=Transformer.from_crs(4326,z.GetProjection(),always_xy=True)
 east,north=tr.transform(*np.meshgrid(l+dx*(np.arange(x)+.5),t+dy*(np.arange(y)+.5)))
 j=np.floor((east-a)/h).astype(int);i=np.floor((north-w)/k).astype(int)
 z0=z.ReadAsArray();ok=(i>=0)&(i<z0.shape[0])&(j>=0)&(j<z0.shape[1]);assert np.all(ok[weights['Uganda']>0])
 res=np.zeros_like(b);res[ok]=z0[i[ok],j[ok]];return res
ref=zhang('history_2020');stats={}
def check(typ,a,b):
 e=abs(float(a)-float(b));c,m=stats.get(typ,[0,0]);stats[typ]=[c+1,max(e,m)];assert e<1e-5,(typ,a,b)
for s in range(1,6):
 c,h=[gdal.Open(str(p)).ReadAsArray() for p in (country[s-1],globe[s-1])]
 assert np.array_equal(c[:11],h[:11])
 for end in (2030,2050,2100):
  z=zhang('ssp%d_%s_%d'%(s,['26','45','70','34','85'][s-1],end))
  ok=(z>0)&(z<6)&(ref>0)&(ref<6)
  M={}
  for tag,cube in [('country-f',c),('global-f',h)]:
   a=cube[10:end-2010];r=cube[11:end-2009]
   M[tag]={'forestcrop':((a==441)|(a==442))&(r==22),'cropgain':(a!=22)&(r==22),'croploss':(a==22)&(r!=22)}
   M[tag]={k:arr.sum(0) for k,arr in M[tag].items()}
  for n,mass in weights.items():
   val=lambda m:float(np.sum(mass*m))
   key=(str(s),str(end),n)
   for k in M['country-f']:
    a=M['country-f'][k]>0;u=M['global-f'][k]>0;row=J[key+(k,)]
    for f,arr in [('country_f',a),('global_f',u),('union',u|a),('intersection',a&u)]:check('overlap_ha',val(arr),row[f+'_unique_ha'])
   for tag,arr in [('country-f',c),('global-f',h)]:
    r=G[key+(tag,)];cur=arr[end-2010]
    for k,j in [('forestcrop','forest_to_crop'),('cropgain','crop_gain'),('croploss','crop_loss')]:check('allocation_ha',val(M[tag][k]),r[j+'_event_ha'])
    for k,j in [(441,'managed_forest'),(442,'unmanaged_forest'),(22,'crop')]:check('allocation_ha',val(cur==k)-val(b==k),r[j+'_net_ha'])
   for tag,start,finish,codes in [('Woodman',b,c[end-2010],[[22],[441,442],[11]]),('Zhang',ref,z,[[1],[2],[4]])]:
    for k,code in zip(('Cropland','Forest','Urban'),codes):
     r=B[key+(tag,k)]
     for col,arr in [('common_terrestrial',ok),('initial',ok&np.isin(start,code)),('final',ok&np.isin(finish,code))]:check('paired_ha',val(arr),r[col+'_area_ha'])
print(stats);(D/'spatial_QC.json').write_text(json.dumps({k:dict(comparisons=v[0],max_abs_ha=v[1]) for k,v in stats.items()},indent=2))
