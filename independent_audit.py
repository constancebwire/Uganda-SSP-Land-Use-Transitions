#!/usr/bin/env python3
"""Independent source-raster audit, with exact partial-cell geographic intersections.
No imports of the original analysis scripts. Corrected UBOS boundaries from the
archived official source are used; full-cell ellipsoidal areas and exact clipped
longitude/latitude cell fractions are assigned to original source cells.
The 10x10 reference weight is independently recreated by block averaging each
region's individual binary mask. GLWD overlap is rechecked separately using a
joint rasterized region/GLWD grid. Original outputs remain unmodified.
"""
from pathlib import Path
import csv, json, hashlib, math
import numpy as np
from osgeo import gdal,ogr,osr
from pyproj import Geod
from scipy import sparse
gdal.UseExceptions();ogr.UseExceptions();osr.UseExceptions()
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'audit';OUT.mkdir(exist_ok=True)
I=ROOT/'inputs';T=ROOT/'tables';Q=ROOT/'qa'
def read_csv(p):
 return list(csv.DictReader(open(p,newline='')))
def save(name,rows):
 with open(OUT/name,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
manifest=read_csv(ROOT/'FILE_MANIFEST_SHA256.csv')
manifest_checks={r['path']:hashlib.sha256((ROOT/r['path']).read_bytes()).hexdigest()==r['sha256'] for r in manifest}
# Only allow a rebuilt SQLite container to differ if its geometry AND attributes match.
bfile='inputs/UBOS_2024_subregions.gpkg'
if not manifest_checks.get(bfile,True):
 from review.geometry_signature import signature
 assert signature(ROOT/bfile)=='bd706df950fca1e983eb955c3ad63ea85ca0c766055062e3aab74569e53b771b'
assert all(v or k==bfile for k,v in manifest_checks.items())
srcs=sorted(I.glob('Woodman*country-f*.tif'));assert len(srcs)==5
ds=gdal.Open(str(srcs[0]));gt=ds.GetGeoTransform();nx,ny=ds.RasterXSize,ds.RasterYSize;N=nx*ny;shape=(ny,nx)
w,s,e,n=gt[0],gt[3]+ny*gt[5],gt[0]+nx*gt[1],gt[3]
ll=osr.SpatialReference();ll.ImportFromEPSG(4326);ll.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
geod=Geod(ellps='WGS84')
cell_areas=np.empty(ny)
for i in range(ny):
 top=gt[3]+i*gt[5];bottom=top+gt[5]
 cell_areas[i]=abs(geod.polygon_area_perimeter([w,w+gt[1],w+gt[1],w],[top,top,bottom,bottom])[0])/10000
ha=np.broadcast_to(cell_areas[:,None],shape).ravel()
bd=ogr.Open(str(I/'UBOS_2024_subregions.gpkg'));ly=bd.GetLayerByName('subregions_analysis')
units=sorted([(f['code'],f['subregion'],f.GetGeometryRef().Clone()) for f in ly]);assert len(units)==17
names=[u[1] for u in units]+['Uganda']
code=[11,22,33,441,442,55,66];K=len(code)
d0=ds.ReadAsArray();land=np.isin(d0[10].ravel(),code)
def raster_geom(geo,scale=1,touched=False):
 m=gdal.GetDriverByName('MEM').Create('',nx*scale,ny*scale,1,gdal.GDT_Byte)
 m.SetGeoTransform((gt[0],gt[1]/scale,0,gt[3],0,gt[5]/scale));m.SetProjection(ll.ExportToWkt())
 v=ogr.GetDriverByName('Memory').CreateDataSource('');l=v.CreateLayer('area',ll,geo.GetGeometryType())
 f=ogr.Feature(l.GetLayerDefn());f.SetGeometry(geo);l.CreateFeature(f)
 gdal.RasterizeLayer(m,[1],l,burn_values=[1],options=['ALL_TOUCHED=TRUE'] if touched else [])
 return m.ReadAsArray()
def box(x,y):
 x0=gt[0]+x*gt[1];x1=x0+gt[1];y0=gt[3]+y*gt[5];y1=y0+gt[5]
 r=ogr.Geometry(ogr.wkbLinearRing)
 for a,b in [(x0,y0),(x1,y0),(x1,y1),(x0,y1),(x0,y0)]:r.AddPoint_2D(a,b)
 p=ogr.Geometry(ogr.wkbPolygon);p.AddGeometry(r);return p
def cellfrac(geo):
 center=raster_geom(geo).astype(float);edge=raster_geom(geo.Boundary(),touched=True)>0
 ys,xs=np.where(edge)
 for y,x in zip(ys,xs):
  p=box(x,y);q=geo.Intersection(p)
  center[y,x]=np.clip(q.GetArea()/abs(gt[1]*gt[5]),0,1)
 return center
# Exact geometric membership and independent 10x10 binary block averaging.
ref=[];exact=[];wr={'dominant':[],'majority':[]};area_rows=[]
scale=10
wv={}
for tag,nm in [('dominant','GLWD_main_class.tif'),('majority','GLWD_main_class_50pct.tif')]:
 # Recreate raster on exactly aligned high-grid; uses actual source category labels.
 a=gdal.Warp('',str(I/nm),format='MEM',dstSRS=ll.ExportToWkt(),outputBounds=(w,s,e,n),width=nx*scale,height=ny*scale,resampleAlg='near',dstNodata=255,outputType=gdal.GDT_Byte,errorThreshold=0).ReadAsArray()
 wv[tag]=(a>=8)&(a<=32)
for i,(c,name,geo) in enumerate(units):
 print('Region',name,flush=True)
 a=raster_geom(geo,scale)
 # independent region-specific reduction, no shared region label multiplication
 r=a.reshape(ny,scale,nx,scale).sum(axis=(1,3),dtype=np.int32).ravel()/100
 f=cellfrac(geo).ravel()
 ref.append(r*ha*land);exact.append(f*ha*land)
 for tag,v in wv.items():
  b=(a & v).reshape(ny,scale,nx,scale).sum(axis=(1,3),dtype=np.int32).ravel()/100
  wr[tag].append(b*ha*land)
 area_rows.append({'subregion':name,'reference_10x10_ha':float((r*ha*land).sum()),'exact_fraction_ha':float((f*ha*land).sum()),'diff_ha':float(((f-r)*ha*land).sum()),'relative_diff_pct':float(((f-r)*ha*land).sum()/(r*ha*land).sum()*100)})
 del a
def extend(rows):
 a=np.array(rows);return np.vstack([a,a.sum(axis=0)])
W=extend(ref);E=extend(exact);WV={k:extend(v) for k,v in wr.items()}
assert np.all(W[-1]/ha<=1.00001) and np.all(E[-1]/ha<=1.00001)
area_rows.append({'subregion':'Uganda','reference_10x10_ha':W[-1].sum(),'exact_fraction_ha':E[-1].sum(),'diff_ha':(E[-1]-W[-1]).sum(),'relative_diff_pct':(E[-1]-W[-1]).sum()/W[-1].sum()*100});save('boundary_sensitivity.csv',area_rows)
# sparse regions × cells matrices: independent dot product against class indicators, 
# and coordinate-wise direct weighted summation of cells that actually change.
Ws=sparse.csr_matrix(W);Es=sparse.csr_matrix(E);WVs={k:sparse.csr_matrix(v) for k,v in WV.items()}
annual=read_csv(T/'annual_off_diagonal_transitions.csv');stocks=read_csv(T/'annual_class_area.csv');cum=read_csv(T/'cumulative_transition_matrices.csv');endp=read_csv(T/'endpoint_transition_matrices.csv');met=read_csv(T/'concealed_forest_conversion.csv');wet=read_csv(T/'wetland_reference_overlap.csv')
namesidx={n:i for i,n in enumerate(names)}
def table_index(rows,keys,v):return {tuple(int(r[k]) if k in ['scenario','year','start_year','end_year','from_code','to_code','class_code','start','end'] else r[k] for k in keys):float(r[v]) for r in rows}
annual_ref=table_index(annual,['subregion','scenario','start_year','end_year','from_code','to_code'],'transition_ha')
stock_ref=table_index(stocks,['subregion','scenario','year','class_code'],'area_ha')
cum_ref=table_index(cum,['subregion','scenario','start','end','from_code','to_code'],'cumulative_transition_event_ha')
end_ref=table_index(endp,['subregion','scenario','start','end','from_code','to_code'],'endpoint_area_ha')
met_ref={(r['subregion'],int(r['scenario']),int(r['start']),int(r['end'])):r for r in met}
wet_ref={(r['subregion'],int(r['scenario']),int(r['start']),int(r['end']),r['wetland_reference']):r for r in wet}
stats={};missing=[];diffrows=[];struct=[]
def cmp(k,a,b,key):
 if not math.isfinite(a) or not math.isfinite(b):raise AssertionError((k,key,a,b))
 d=abs(a-b)
 o=stats.setdefault(k,{'count':0,'max_abs_error_ha':0.,'max_key':None,'count_over_0_01ha':0})
 o['count']+=1
 if d>o['max_abs_error_ha']:o['max_abs_error_ha']=float(d);o['max_key']=list(key)
 if d>.01:o['count_over_0_01ha']+=1
 if d>.01 and len(missing)<100:missing.append((k,key,a,b,d))
def areas(x,mat):
 return np.stack([np.asarray(mat@(x==c).astype(float)).ravel() for c in code],axis=1)
def trans(x,y,mat,diag=False):
 m=np.zeros((len(names),K,K))
 if diag:
  pairs=np.unique(np.stack((x[land],y[land]),axis=1),axis=0)
  for a,b in pairs:
   m[:,code.index(a),code.index(b)]=np.asarray(mat@((x==a)&(y==b)).astype(float)).ravel()
 else:
  mask=(x!=y)&land
  if mask.any():
   pairs=np.unique(np.stack((x[mask],y[mask]),axis=1),axis=0)
   for a,b in pairs:
    m[:,code.index(a),code.index(b)]=np.asarray(mat@((x==a)&(y==b)).astype(float)).ravel()
 return m
def metrics(c,ini,fin,unique):
 gain=c.sum(axis=1);loss=c.sum(axis=2);net=fin-ini;fc=c[:,3,1]+c[:,4,1];h=np.maximum(0,fc-np.maximum(0,net[:,1]))
 return dict(crop_gross_gain_event_ha=gain[:,1],crop_gross_loss_event_ha=loss[:,1],crop_net_ha=net[:,1],crop_gross_turnover_event_ha=gain[:,1]+loss[:,1],crop_offsetting_event_ha=gain[:,1]+loss[:,1]-abs(net[:,1]),forest_to_crop_event_ha=fc,concealed_forest_conversion_lower_bound_event_ha=h,unique_forest_to_crop_area_ha=unique[0],unique_crop_gain_area_ha=unique[1],unique_crop_loss_area_ha=unique[2],forest_net_ha=net[:,3]+net[:,4],crop_start_ha=ini[:,1],crop_end_ha=fin[:,1],managed_forest_to_crop_event_ha=c[:,3,1],unmanaged_forest_to_crop_event_ha=c[:,4,1])
periods=[(2010,2020),(2020,2030),(2030,2050),(2050,2100),(2020,2050),(2020,2100)]
for scen,p in enumerate(srcs,1):
 print('Audit scenario',scen,flush=True)
 d=gdal.Open(str(p));assert d.RasterCount==91 and d.GetGeoTransform()==gt
 assert all(d.GetRasterBand(i+1).GetDescription()==str(2010+i) for i in range(91))
 a=d.ReadAsArray().reshape(91,N);assert np.array_equal(a[:11],d0[:11].reshape(11,N)) and np.isin(a[:,land],code).all()
 assert np.array_equal(a[10:,land]==11,np.broadcast_to(a[10,land]==11,(81,land.sum())))
 aset=[];eset=[];fset=[];efset=[]
 for i,arr in enumerate(a):
  if i<=10 and scen!=1:
   st=areas(arr,Ws);et=areas(arr,Es)
  else:
   st=areas(arr,Ws);et=areas(arr,Es);sno=0 if i<=10 else scen
   for ri,nm in enumerate(names):
    for ci,cc in enumerate(code):cmp('annual_stocks',st[ri,ci],stock_ref[(nm,sno,2010+i,cc)],(nm,sno,2010+i,cc))
  aset.append(st);eset.append(et)
  if i:
   m=trans(a[i-1],arr,Ws);em=trans(a[i-1],arr,Es);fset.append(m);efset.append(em)
   if i>10 or scen==1:
    sno=0 if i<=10 else scen
    for ri,nm in enumerate(names):
     for ci,cc in enumerate(code):
      for cj,dd in enumerate(code):
       if ci!=cj:cmp('annual_flows',m[ri,ci,cj],annual_ref.get((nm,sno,2009+i,2010+i,cc,dd),0),(nm,sno,2009+i,2010+i,cc,dd))
 for start,end in periods:
  if end==2020 and scen!=1:continue
  si=start-2010;ei=end-2010;sno=0 if end==2020 else scen
  c=np.sum(fset[si:ei],axis=0);ce=np.sum(efset[si:ei],axis=0)
  ec=trans(a[si],a[ei],Ws,True)
  fmask=np.zeros(N,bool);gmask=np.zeros(N,bool);lmask=np.zeros(N,bool)
  for j in range(si,ei):
   fmask|=np.isin(a[j],[441,442])&(a[j+1]==22)
   gmask|=(a[j]!=22)&(a[j+1]==22)
   lmask|=(a[j]==22)&(a[j+1]!=22)
  u=[np.asarray(Ws@m.astype(float)).ravel() for m in [fmask,gmask,lmask]]
  ue=[np.asarray(Es@m.astype(float)).ravel() for m in [fmask,gmask,lmask]]
  mm=metrics(c,aset[si],aset[ei],u);me=metrics(ce,eset[si],eset[ei],ue)
  wetcalc={tag:(np.asarray(wp@gmask.astype(float)).ravel(),np.asarray(wp@fmask.astype(float)).ravel(),np.asarray(wp.sum(axis=1)).ravel()) for tag,wp in WVs.items()}
  # Recompute national, sub-regional, net and gross values directly from rasters.
  for ri,nm in enumerate(names):
   for ci,cc in enumerate(code):
    for cj,dd in enumerate(code):
     if ci!=cj:cmp('cumulative_flows',c[ri,ci,cj],cum_ref[(nm,sno,start,end,cc,dd)],(nm,sno,start,end,cc,dd))
     cmp('endpoint_matrices',ec[ri,ci,cj],end_ref[(nm,sno,start,end,cc,dd)],(nm,sno,start,end,cc,dd))
   for key,v in mm.items():
    if key in met_ref[(nm,sno,start,end)]:cmp('period_metrics_'+key,float(v[ri]),float(met_ref[(nm,sno,start,end)][key]),(nm,sno,start,end,key))
   for tag,wp in WVs.items():
    row=wet_ref[(nm,sno,start,end,tag)]
    wo,wf,wa=wetcalc[tag]
    for key,v in [('unique_crop_gain_wetland_overlap_ha',wo),('unique_forest_to_crop_wetland_overlap_ha',wf),('reference_footprint_ha',wa)]:
     cmp('wetland_'+key,float(v[ri]),float(row[key]),(nm,sno,start,end,tag))
   if start==2020 and end in [2050,2100]:
    for k in ['crop_net_ha','forest_net_ha','crop_gross_turnover_event_ha','forest_to_crop_event_ha','concealed_forest_conversion_lower_bound_event_ha']:
     v=float(mm[k][ri]);vv=float(me[k][ri])
     diffrows.append(dict(subregion=nm,scenario=sno,start=start,end=end,indicator=k,original_weight_ha=v,exact_clipped_weight_ha=vv,difference_ha=vv-v,abs_difference_ha=abs(vv-v),sign_reference=int(np.sign(v)) if abs(v)>1e-6 else 0,sign_exact=int(np.sign(vv)) if abs(vv)>1e-6 else 0))
  if start==2020 and end==2050:
   for ri,nm in enumerate(names):
    crop_losses=np.array([fset[j][ri,1,:].sum() for j in range(10,40)])
    if crop_losses.sum()>0:
     maxj=int(np.argmax(crop_losses));struct.append(dict(subregion=nm,scenario=sno,total_crop_loss_event_ha=crop_losses.sum(),peak_end_year=2021+maxj,peak_crop_loss_event_ha=crop_losses[maxj],peak_pct_total=100*crop_losses[maxj]/crop_losses.sum()))
# Audit Zhang with a direct endpoint indicator product on the original common grid.
zrows=read_csv(T/'Zhang_urban_supplement.csv')
zref={(r['subregion'],int(r['scenario']),int(r['start']),int(r['end']),r['wetland_reference']):r for r in zrows}
def zw(p):
 return gdal.Warp('',str(p),format='MEM',dstSRS=ll.ExportToWkt(),outputBounds=(w,s,e,n),width=nx,height=ny,resampleAlg='near',dstNodata=0,outputType=gdal.GDT_Byte,errorThreshold=0).ReadAsArray().ravel()
basez=zw(I/'Zhang_history_2020.tif')
cross=[]
for scen,fr in enumerate(['26','45','70','34','85'],1):
 print('Zhang',scen,flush=True)
 z={2020:basez,**{y:zw(I/f'Zhang_ssp{scen}_{fr}_{y}.tif') for y in (2030,2050,2100)}}
 for b in [2030,2050,2100]:
  # Broader structural sensitivity: restrict both endpoints to common terrestrial cells
  # and compare endpoint crop and forest stocks. Retain all 5 scenario labels separately.
  valid=land&np.isin(basez,[1,2,3,4,5])&np.isin(z[b],[1,2,3,4,5])
  for c,nm in [(1,'Cropland'),(2,'Forest'),(4,'Urban')]:
   aa=np.asarray(Ws@((basez==c)&valid).astype(float)).ravel()
   bb=np.asarray(Ws@((z[b]==c)&valid).astype(float)).ravel()
   for i,name in enumerate(names):
    cross.append(dict(subregion=name,model='Zhang',scenario=scen,forcing=fr,start=2020,end=b,broad_class=nm,start_area_ha=aa[i],end_area_ha=bb[i],net_endpoint_ha=bb[i]-aa[i],pct_change_from_model_baseline=(bb[i]-aa[i])/aa[i]*100 if aa[i]>0 else '',common_terrestrial_ha=float(np.asarray(Ws@valid.astype(float))[i])))
 for start,end in [(2020,2030),(2020,2050),(2020,2100),(2030,2050),(2050,2100)]:
  ug=np.isin(z[start],[1,2,3,5])&(z[end]==4)
  cg=(z[start]==1)&ug
  a=np.asarray(Ws@ug.astype(float)).ravel();b=np.asarray(Ws@cg.astype(float)).ravel()
  for tag,wp in WVs.items():
   o=np.asarray(wp@ug.astype(float)).ravel()
   for i,name in enumerate(names):
    r=zref[(name,scen,start,end,tag)]
    for k,v in [('projected_new_urban_footprint_ha',a),('cropland_to_urban_endpoint_ha',b),('urban_gain_wetland_footprint_overlap_ha',o)]:cmp('Zhang_'+k,float(v[i]),float(r[k]),(name,scen,start,end,tag))
save('exact_weight_metric_sensitivity.csv',diffrows);save('temporal_concentration.csv',struct);save('Zhang_broad_class_endpoint_sensitivity.csv',cross)
report={'manifest_verified_files':len(manifest_checks),'all_manifest_hashes_match':all(manifest_checks.values()),'geometry_content_check_used':not manifest_checks.get(bfile,True),'independent_reference_method':'region-specific binary 10x10 masks averaged directly per cell, source code comparisons via sparse region-cell dot products, explicit changed-class pairs; exact planar cell intersection fractions weighted by WGS84 geodesic full cell area as independent alternate','comparisons':stats,'mismatches_above_0_01ha':missing,'all_recalculated_values_within_0_01ha':not missing,'max_boundary_relative_area_difference_pct':max(abs(r['relative_diff_pct']) for r in area_rows),'max_exact_sensitivity_by_indicator_ha':{k:max(r['abs_difference_ha'] for r in diffrows if r['indicator']==k) for k in set(r['indicator'] for r in diffrows)},'exact_sensitivity_sign_changes':[r for r in diffrows if r['sign_reference']!=r['sign_exact'] and max(abs(r['original_weight_ha']),abs(r['exact_clipped_weight_ha']))>=1]}
(OUT/'independent_audit_QA.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2),flush=True)
