"""Fresh computation from native windows. No imports from the production pipeline."""
import csv,json,os
from pathlib import Path
from collections import defaultdict
import numpy as np
from osgeo import ogr,gdal
from pyproj import Geod
gdal.UseExceptions();ogr.UseExceptions()
D=Path(__file__).resolve().parent
os.chdir(D.parent)
def rows(name):
 with open(name+'.csv') as f:return list(csv.DictReader(f))
def write(file,data):
 with (D/(file+'.csv')).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
units=ogr.Open('inputs/UBOS_2024_subregions.gpkg');l=units.GetLayerByName('subregions_analysis')
names={int(f['code']):f['subregion'] for f in l};assert len(names)==17
names[255]='Uganda'
paths=sorted(Path('inputs').glob('Woodman*.tif'));d=gdal.Open(str(paths[0]));y,x=d.RasterYSize,d.RasterXSize
gt=d.GetGeoTransform();left,dx,_,top,_,dy=gt
print(gt,d.GetSpatialRef().GetAuthorityCode(None),l.GetSpatialRef().GetAuthorityCode(None),flush=True);assert d.GetSpatialRef().GetAuthorityCode(None)==l.GetSpatialRef().GetAuthorityCode(None)=='4326' and abs(dx-.01)<1e-8
hi=gdal.GetDriverByName('MEM').Create('',x*10,y*10)
hi.SetGeoTransform((left,dx/10,0,top,0,dy/10));hi.SetProjection(d.GetProjection())
gdal.RasterizeLayer(hi,[1],l,options=['ATTRIBUTE=code'])
grid=hi.ReadAsArray().reshape(y,10,x,10)
geod=Geod(ellps='WGS84')
a=np.array([abs(geod.polygon_area_perimeter([0,0,dx,dx],[u,u+dy,u+dy,u])[0])/1e4 for u in top+np.arange(y)*dy])[:,None]
classes=[11,22,33,441,442,55,66];mask=np.isin(d.GetRasterBand(11).ReadAsArray(),classes)
W={}
for k,n in names.items():
 weight=a*mask*(grid==k if k!=255 else grid>0).mean(axis=(1,3))
 ids=np.flatnonzero(weight);W[n]=(ids,weight.ravel()[ids])
def index(fn,ids,val):
 r=rows(fn);out={tuple(str(row[i]) for i in ids.split()):float(row[val]) for row in r};assert len(out)==len(r);return out
stocks=index('tables/annual_class_area','scenario subregion year class_code','area_ha')
flows=index('tables/annual_off_diagonal_transitions','scenario subregion end_year from_code to_code','transition_ha')
mt=index('tables/endpoint_transition_matrices','scenario subregion start end from_code to_code','endpoint_area_ha')
cum=index('tables/cumulative_transition_matrices','scenario subregion start end from_code to_code','cumulative_transition_event_ha')
summary={(int(r['scenario']),r['subregion'],int(r['start']),int(r['end'])):r for r in rows('tables/concealed_forest_conversion')}
obs=defaultdict(list)
def test(k,a,b):
 e=abs(float(a)-float(b));obs[k].append(e);assert e<.00001,(k,a,b)
out=[];times=[];hist=d.ReadAsArray()[:11]
for s,p in enumerate(paths,1):
 print(s,flush=True)
 z=gdal.Open(str(p));assert z.GetGeoTransform()==gt and z.GetSpatialRef().IsSame(d.GetSpatialRef())
 cube=z.ReadAsArray();assert np.array_equal(cube[:11],hist)
 assert all(z.GetRasterBand(i+1).GetDescription()==str(2010+i) for i in range(91))
 cube=cube.reshape(91,-1)
 for n,(ids,w) in W.items():
  b=cube[:,ids];assert np.isin(b,classes).all()
  assert np.all((b[10:]==11)==(b[10]==11))
  ar=lambda v: np.sum(w*v,dtype='float64')
  ev=np.zeros((90,7,7));lookup=np.zeros(443,int);lookup[classes]=np.arange(7)
  for t,r in enumerate(b):
   if t<=10 and s>1:continue
   sc=str(0 if t<=10 else s);yr=str(2010+t)
   for c in classes:test('annual stocks',ar(r==c),stocks[sc,n,yr,str(c)])
   if t==0:continue
   delta=r!=b[t-1]
   ev[t-1]=np.bincount(lookup[b[t-1,delta]]*7+lookup[r[delta]],weights=w[delta],minlength=49).reshape(7,7)
   for i,c in enumerate(classes):
    for j,e in enumerate(classes):
     if i!=j:test('annual off-diagonal',ev[t-1,i,j],flows.get((sc,n,yr,str(c),str(e)),0))
   times.append(dict(subregion=n,scenario=sc,end_year=yr,forest_crop=ev[t-1,3:5,1].sum(),crop_loss=ev[t-1,1].sum(),crop_gain=ev[t-1,:,1].sum(),forest_switch=ev[t-1,4,3],all_change=ar(delta)))
  for u,v in [(0,10),(10,20),(20,40),(40,90),(10,40),(10,90)]:
   if not u and s!=1:continue
   sc=s if u else 0;key=(str(sc),n,str(u+2010),str(v+2010));rec=summary[sc,n,u+2010,v+2010];mat=ev[u:v].sum(0)
   for i,c in enumerate(classes):
    for j,e in enumerate(classes):
     kk=key+(str(c),str(e))
     test('endpoints',ar((b[u]==c)&(b[v]==e)),mt[kk])
     if i!=j:test('cumulative',mat[i,j],cum[kk])
   prev=b[u:v];cur=b[u+1:v+1];m=(cur==22)&(prev!=22);f=m&((prev==441)|(prev==442));loss=(cur!=22)&(prev==22)
   net=ar(b[v]==22)-ar(b[u]==22);F=ar(f.sum(0));H=max(0,F-max(0,net))
   for k,h in [('crop_net_ha',net),('forest_to_crop_event_ha',F),('concealed_forest_conversion_lower_bound_event_ha',H),('unique_crop_gain_area_ha',ar(m.any(0))),('unique_crop_loss_area_ha',ar(loss.any(0))),('unique_forest_to_crop_area_ha',ar(f.any(0))),('crop_gross_gain_event_ha',ar(m.sum(0))),('crop_gross_loss_event_ha',ar(loss.sum(0)))]:test('diagnostics',h,rec[k])
   if (u,v)==(10,40):
    ls=ev[u:v,1,:].sum(1);md=ar(b[v]==441)-ar(b[u]==441);ud=ar(b[v]==442)-ar(b[u]==442)
    out.append(dict(subregion=n,scenario=s,land_ha=w.sum(),crop_net_ha=net,crop_pp=100*net/w.sum(),forest_net=md+ud,managed_net=md,unmanaged_net=ud,F_ha=F,H_ha=H,loss_peak_year=2021+ls.argmax() if ls.sum() else '',loss_peak_share=ls.max()/ls.sum() if ls.sum() else '',loss_ex_peak=ls.sum()-ls.max(),first_F_year=2021+f.any(1).argmax() if F else '',F_years=f.any(1).sum(),F_cells=f.any(0).sum(),F_endpoint=ar(np.isin(b[u],[441,442])&(b[v]==22))))
write('regional_checks',out);write('annual_diagnostics',times)
report={k:dict(n=len(v),max_error_ha=max(v)) for k,v in obs.items()}
print(report);(D/'fresh_QC.json').write_text(json.dumps(report,indent=2))
