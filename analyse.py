#!/usr/bin/env python3
"""Native-grid annual gross transitions and sector-relevant contextual indicators."""
from pathlib import Path
import csv,json,hashlib,math
from osgeo import gdal,ogr,osr
from pyproj import Geod
import numpy as np
from scipy import sparse
gdal.UseExceptions();ogr.UseExceptions();osr.UseExceptions()
ROOT=Path(__file__).resolve().parent;I=ROOT/'inputs';T=ROOT/'tables';R=ROOT/'analysis';Q=ROOT/'qa'
for d in [T,R,Q]:d.mkdir(exist_ok=True)
def sr(e):
 s=osr.SpatialReference();s.ImportFromEPSG(e);s.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER);return s
LL=sr(4326);EQ=sr(6933)
SC={1:'26',2:'45',3:'70',4:'60',5:'85'}
CL={11:'Urban',22:'Cropland',33:'Pasture/rangeland',441:'Managed forest',442:'Unmanaged forest',55:'Unmanaged grass/shrubland',66:'Sparse/no vegetation'}
codes=list(CL);K=len(codes);lut=np.full(65536,255,np.uint8)
for i,c in enumerate(codes):lut[c]=i
U,C,P,MF,UF,G,S=[codes.index(k) for k in (11,22,33,441,442,55,66)]
HISTORY=list(range(2010,2021));YEARS=list(range(2010,2101));FOREST=[MF,UF];periods=[(2010,2020),(2020,2030),(2030,2050),(2050,2100),(2020,2050),(2020,2100)]
def file(s):return I/f'Woodman_SSP{s}_RCP{SC[s]}_country-f_Uganda_2010_2100.tif'
sourceq=json.load(open(Q/'woodman_source_integrity.json'));sourcehash={r['scenario']:r['regional_sha256'] for r in sourceq}
def read(s):
 f=file(s);assert hashlib.sha256(f.read_bytes()).hexdigest()==sourcehash[s]
 ds=gdal.Open(str(f));assert ds.RasterCount==91 and all(ds.GetRasterBand(i+1).GetDescription()==str(y) for i,y in enumerate(YEARS))
 assert ds.GetGeoTransform()==gt and ds.RasterXSize==nx and ds.RasterYSize==ny
 return ds.ReadAsArray().astype(np.uint16)
ds=gdal.Open(str(file(1)));gt=ds.GetGeoTransform();nx,ny=ds.RasterXSize,ds.RasterYSize;bounds=(gt[0],gt[3]+ny*gt[5],gt[0]+nx*gt[1],gt[3]);shape=(ny,nx);N=nx*ny;ds=None
g=Geod(ellps='WGS84');row_area=[]
for y in range(ny):
 n=gt[3]+y*gt[5];s=n+gt[5];west=gt[0];east=west+gt[1]
 a,_=g.polygon_area_perimeter([west,east,east,west],[n,n,s,s]);row_area.append(abs(a)/10000)
cell_ha=np.repeat(np.array(row_area),nx)
bd=ogr.Open(str(I/'UBOS_2024_subregions.gpkg'));l=bd.GetLayerByName('subregions_analysis')
units=[(f['code'],f['subregion'],f['region'],f.GetGeometryRef().Clone(),float(f['area_km2'])) for f in l];units.sort(key=lambda x:x[0]);assert len(units)==17
names=[u[1] for u in units];M=len(units);names+=['Uganda'];NN=M+1
def writer(name,rows):
 if rows:
  with (T/f'{name}.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def meta(i):return dict(code=units[i][0] if i<M else 'UGA',subregion=names[i],region=units[i][2] if i<M else 'National')
def pct(x,y):return float(x/y*100) if y>0 else None
# Fractional native cell membership by 10x10 sub-cell centers; area uses geodesic row calculation.
# For aquatic overlays the same sub-cells are tested against the source GLWD category,
# avoiding multiplication of unrelated subregional and wetland proportions.
def weights(n=10,wet=False):
 hi_gt=(gt[0],gt[1]/n,0,gt[3],0,gt[5]/n);H,W=ny*n,nx*n
 mem=gdal.GetDriverByName('MEM').Create('',W,H,1,gdal.GDT_Byte);mem.SetGeoTransform(hi_gt);mem.SetProjection(LL.ExportToWkt())
 v=ogr.GetDriverByName('Memory').CreateDataSource('');vl=v.CreateLayer('area',LL,ogr.wkbMultiPolygon);vl.CreateField(ogr.FieldDefn('label',ogr.OFTInteger))
 for i,(_,_,_,geo,_) in enumerate(units):
  f=ogr.Feature(vl.GetLayerDefn());f['label']=i+1;f.SetGeometry(geo);vl.CreateFeature(f)
 gdal.RasterizeLayer(mem,[1],vl,options=['ATTRIBUTE=label'])
 labs=mem.ReadAsArray();mem=None
 wetmaps={}
 if wet:
  for tag,nm in [('dominant','GLWD_main_class.tif'),('majority','GLWD_main_class_50pct.tif')]:
   f=I/nm;expected={x['file']:x['sha256'] for x in json.load(open(Q/'GLWD_window_QA.json'))};assert hashlib.sha256(f.read_bytes()).hexdigest()==expected[nm]
   a=gdal.Warp('',str(f),format='MEM',dstSRS=LL.ExportToWkt(),outputBounds=bounds,width=W,height=H,resampleAlg='near',dstNodata=255,outputType=gdal.GDT_Byte,errorThreshold=0).ReadAsArray()
   wetmaps[tag]=np.isin(a,np.arange(8,33))
 arrays={'membership':np.zeros((M,N),np.float64)}
 for k in wetmaps:arrays[k]=np.zeros((M,N),np.float64)
 for lo in range(0,H,20*n):
  lab=labs[lo:lo+20*n];yy,xx=np.nonzero(lab);reg=lab[yy,xx].astype(np.int32)-1;subrows=lab.shape[0]//n;nc=subrows*nx
  cell=(yy//n)*nx+xx//n
  idx=reg*nc+cell
  a=np.bincount(idx,minlength=M*nc).reshape(M,nc).astype(float)/(n*n)
  at=(lo//n)*nx;arrays['membership'][:,at:at+nc]=a
  for k,w in wetmaps.items():
   mask=w[lo:lo+lab.shape[0]][yy,xx]
   arrays[k][:,at:at+nc]=np.bincount(idx[mask],minlength=M*nc).reshape(M,nc)/(n*n)
 for k,a in arrays.items():
  if k!='membership':assert np.all(a<=arrays['membership']+1e-12)
 for k,a in arrays.items():arrays[k]=sparse.csr_matrix(a*cell_ha)
 del labs,wetmaps
 return arrays
print('Building fractional weights',flush=True)
ws=weights(10,True);W=ws['membership'];Walt=weights(20,False)['membership']
base=read(1);ref=base[10];land=np.isin(ref,codes).ravel()
assert np.all(lut[base[:,land.reshape(shape)]]<K),'Unexpected non-terrestrial class within fixed reference'
def sumrows(w):return np.r_[np.asarray(w.sum(axis=1)).ravel(),float(w.sum())]
def national(a):return np.concatenate([a,np.sum(a,axis=0,keepdims=True)],axis=0)
def mens(w,mask):return national(np.asarray(w@mask.ravel().astype(float))[:,None])[:,0]
fullarea=sumrows(W);landarea=mens(W,land);altarea=mens(Walt,land)
qa={'fixed_terrestrial_area_ha':{names[i]:landarea[i] for i in range(NN)},'native_grid':{'geotransform':gt,'shape':shape,'bounds':bounds,'geodesic_cell_area_ha_min_max':[min(row_area),max(row_area)]},'membership_subcells':10,'area_sensitivity_subcells':20,'alt_terrestrial_max_pct_difference':max(abs(altarea-landarea)/landarea*100),'native_region_polygon_area_comparison':[{**meta(i),'polygon_km2':units[i][4] if i<M else sum(x[4] for x in units),'weighted_full_km2':fullarea[i]/100,'fixed_2020_terrestrial_km2':landarea[i]/100,'20_subcell_terrestrial_km2':altarea[i]/100}for i in range(NN)]}
writer('subregional_area_QA',qa['native_region_polygon_area_comparison'])
# Mask weights to common terrestrial reference once. Urban and other terrestrial classes remain in denominator.
W=W.multiply(land).tocsr();W.eliminate_zeros()
for tag in ('dominant','majority'):
 ws[tag]=ws[tag].multiply(land).tocsr();ws[tag].eliminate_zeros()
wetarea={k:sumrows(ws[k]) for k in ('dominant','majority')}
# Compact native weights for editable displays; not used as alternative source data.
def rast(nm,x,typ=gdal.GDT_Float32,nd=-9999):
 d=gdal.GetDriverByName('GTiff').Create(str(R/(nm+'.tif')),nx,ny,1,typ,options=['TILED=YES','COMPRESS=DEFLATE']);d.SetGeoTransform(gt);d.SetProjection(LL.ExportToWkt());d.GetRasterBand(1).SetNoDataValue(nd);d.GetRasterBand(1).WriteArray(x.reshape(shape));d=None
national_frac=np.asarray(ws['membership'].sum(axis=0)).ravel()/cell_ha
rast('national_fraction',national_frac)
region_labels=np.asarray(ws['membership'].argmax(axis=0)).ravel()+1
rast('subregion_dominant_display',np.where(national_frac>0,region_labels,0),gdal.GDT_Byte,0)
for k in ('dominant','majority'):
 rast('wetland_'+k+'_fraction',np.asarray(ws[k].sum(axis=0)).ravel()/cell_ha)
# Weighted categorical area / matrix via sparse-entry bincount: every valid region-cell intersection.
ind=W.indices;reg=np.repeat(np.arange(M),np.diff(W.indptr));mass=W.data
def mat(a,b):
 z=a[ind].astype(np.int32)*K+b[ind]
 res=np.bincount(reg*K*K+z,weights=mass,minlength=M*K*K).reshape(M,K,K)
 return national(res)
def classarea(a):
 res=np.bincount(reg*K+a[ind],weights=mass,minlength=M*K).reshape(M,K)
 return national(res)
def metric(m):
 off=m.copy(); off[:,np.arange(K),np.arange(K)]=0; gain=off.sum(axis=1);loss=off.sum(axis=2)
 return gain,loss,gain-loss
def fm(m):return m[:,MF,C]+m[:,UF,C]
annual=[];areas=[];mats=[];metrics=[];class_metrics=[];endpoint=[];wetrows=[];urbanrows=[];changeqa=[]
firsthist=base[:11].copy()
print('Annual accounting',flush=True)
for scenario in SC:
 print('Scenario',scenario,flush=True)
 raw=base if scenario==1 else read(scenario)
 assert np.array_equal(raw[:11],firsthist),'Historic layers differ'
 assert np.all(lut[raw[:,land.reshape(shape)]]<K),'nonterrestrial in fixed domain'
 static=np.count_nonzero((raw[11:]==11)!=(raw[10]==11));assert static==0
 idx=lut[raw.reshape(91,N)]
 ac=np.array([classarea(a) for a in idx])
 for y in YEARS:
  if y<=2020 and scenario!=1:continue
  yr=y-2010;s=0 if y<=2020 else scenario
  for i in range(NN):
   for j,c in enumerate(codes):areas.append({**meta(i),'scenario':s,'year':y,'class_code':c,'land_class':CL[c],'area_ha':ac[yr,i,j],'pct_fixed_land':pct(ac[yr,i,j],landarea[i])})
 # Each historical endpoint appears once; future all five.
 mlist=[]
 for t in range(90):
  ya,yb=2010+t,2011+t
  a,b=idx[t],idx[t+1];m=mat(a,b);mlist.append(m)
  # Row and column margins against year-wise stock separately.
  err=max(np.max(abs(m.sum(axis=2)-ac[t])),np.max(abs(m.sum(axis=1)-ac[t+1])));assert err<1e-5,err;changeqa.append(float(err))
  if yb<=2020 and scenario!=1:continue
  s=0 if yb<=2020 else scenario
  # Nonzero off-diagonal annual flow records; missing combinations are zero.
  for i,j,k in zip(*np.nonzero(m)):
   if j==k:continue
   annual.append({**meta(i),'scenario':s,'start_year':ya,'end_year':yb,'from_code':codes[j],'from_class':CL[codes[j]],'to_code':codes[k],'to_class':CL[codes[k]],'transition_ha':m[i,j,k]})
 mlist=np.asarray(mlist)
 for start,end in periods:
  if end<=2020 and scenario!=1:continue
  sn=0 if end<=2020 else scenario;dur=end-start;beg=start-2010;fin=end-2010
  mm=mlist[beg:fin].sum(axis=0)
  em=mat(idx[beg],idx[fin]);gain,loss,net=metric(mm)
  # Cumulative flow exact identity with endpoint stocks.
  error=np.max(abs(net-(ac[fin]-ac[beg])));assert error<1e-4,error;changeqa.append(float(error))
  assert np.all(net[:,C] <= gain[:,C]+1e-8)
  fc=fm(mm);h=np.maximum(0,fc-np.maximum(0,net[:,C]))
  # Unique ever-converted footprints retained separately from cumulative transition event area.
  unique_f2c=np.zeros(N,bool);unique_cgain=np.zeros(N,bool);unique_closs=np.zeros(N,bool)
  for t in range(beg,fin):
   a,b=idx[t],idx[t+1]
   unique_f2c|=np.isin(a,FOREST)&(b==C)
   unique_cgain|=(a!=C)&(b==C)
   unique_closs|=(a==C)&(b!=C)
  uniq_fc=mens(W,unique_f2c);uniq_cg=mens(W,unique_cgain);uniq_cl=mens(W,unique_closs)
  for i in range(NN):
   assert uniq_fc[i] <= fc[i]+1e-7 and uniq_cg[i]<=gain[i,C]+1e-7 and uniq_cl[i]<=loss[i,C]+1e-7
   ff_start=ac[beg,i,MF]+ac[beg,i,UF];ff_end=ac[fin,i,MF]+ac[fin,i,UF]
   metrics.append({**meta(i),'scenario':sn,'start':start,'end':end,'years':dur,'fixed_land_ha':landarea[i],'crop_start_ha':ac[beg,i,C],'crop_end_ha':ac[fin,i,C],'crop_gross_gain_event_ha':gain[i,C],'crop_gross_loss_event_ha':loss[i,C],'crop_net_ha':net[i,C],'crop_gross_turnover_event_ha':gain[i,C]+loss[i,C],'crop_offsetting_event_ha':gain[i,C]+loss[i,C]-abs(net[i,C]),'forest_to_crop_event_ha':fc[i],'managed_forest_to_crop_event_ha':mm[i,MF,C],'unmanaged_forest_to_crop_event_ha':mm[i,UF,C],'pasture_to_crop_event_ha':mm[i,P,C],'grass_shrub_to_crop_event_ha':mm[i,G,C],'crop_to_forest_event_ha':mm[i,C,MF]+mm[i,C,UF],'crop_to_pasture_event_ha':mm[i,C,P],'crop_to_urban_event_ha':mm[i,C,U],'forest_start_ha':ff_start,'forest_end_ha':ff_end,'forest_net_ha':ff_end-ff_start,'concealed_forest_conversion_lower_bound_event_ha':h[i],'concealed_share_of_forest_to_crop_pct':pct(h[i],fc[i]),'forest_to_crop_ha_per_year':fc[i]/dur,'forest_to_crop_pct_land_per_year':pct(fc[i]/dur,landarea[i]),'concealed_ha_per_year':h[i]/dur,'concealed_pct_land_per_year':pct(h[i]/dur,landarea[i]),'unique_forest_to_crop_area_ha':uniq_fc[i],'unique_crop_gain_area_ha':uniq_cg[i],'unique_crop_loss_area_ha':uniq_cl[i],'endpoint_forest_to_crop_ha':fm(em)[i]})
   for j,c in enumerate(codes):
    class_metrics.append({**meta(i),'scenario':sn,'start':start,'end':end,'years':dur,'class_code':c,'land_class':CL[c],'start_area_ha':ac[beg,i,j],'end_area_ha':ac[fin,i,j],'gain_event_ha':gain[i,j],'loss_event_ha':loss[i,j],'net_ha':net[i,j],'gross_event_ha':gain[i,j]+loss[i,j],'offsetting_event_ha':gain[i,j]+loss[i,j]-abs(net[i,j]),'net_pct_fixed_land':pct(net[i,j],landarea[i]),'gross_pct_land_per_year':pct((gain[i,j]+loss[i,j])/dur,landarea[i])})
    for k,c2 in enumerate(codes):
     if j!=k:mats.append({**meta(i),'scenario':sn,'start':start,'end':end,'years':dur,'from_code':c,'from_class':CL[c],'to_code':c2,'to_class':CL[c2],'cumulative_transition_event_ha':mm[i,j,k],'ha_per_year':mm[i,j,k]/dur,'pct_land_per_year':pct(mm[i,j,k]/dur,landarea[i])})
     endpoint.append({**meta(i),'scenario':sn,'start':start,'end':end,'from_code':c,'from_class':CL[c],'to_code':c2,'to_class':CL[c2],'endpoint_area_ha':em[i,j,k]})
  for tag in ('dominant','majority'):
   overlap=mens(ws[tag],unique_cgain);overlap_fc=mens(ws[tag],unique_f2c)
   for i in range(NN):
    assert overlap[i]<=min(wetarea[tag][i],uniq_cg[i])+1e-7
    wetrows.append({**meta(i),'scenario':sn,'start':start,'end':end,'wetland_reference':tag,'reference_footprint_ha':wetarea[tag][i],'unique_crop_gain_area_ha':uniq_cg[i],'unique_crop_gain_wetland_overlap_ha':overlap[i],'pct_reference_footprint_overlapped':pct(overlap[i],wetarea[tag][i]),'pct_unique_crop_gain_overlap':pct(overlap[i],uniq_cg[i]),'unique_forest_to_crop_wetland_overlap_ha':overlap_fc[i]})
  if (start,end)==(2020,2050) or (start,end)==(2020,2100):
   rast(f'woodman_SSP{scenario}_unique_forest_to_crop_{end}',np.where(land& (national_frac>0),unique_f2c.astype(np.uint8)+1,0),gdal.GDT_Byte,0)
   rast(f'woodman_SSP{scenario}_unique_crop_gain_{end}',np.where(land&(national_frac>0),unique_cgain.astype(np.uint8)+1,0),gdal.GDT_Byte,0)
 for y in [2010,2020,2030,2050,2100]:
  if y<=2020 and scenario!=1:continue
  ras=raw[y-2010].ravel();rast(f'woodman_{"historical" if y<=2020 else "SSP"+str(scenario)}_{y}',np.where(national_frac>0,ras,0),gdal.GDT_UInt16,0)
 del raw,idx,ac,mlist
writer('annual_off_diagonal_transitions',annual);writer('annual_class_area',areas);writer('cumulative_transition_matrices',mats);writer('gross_net_class_summary',class_metrics);writer('concealed_forest_conversion',metrics);writer('endpoint_transition_matrices',endpoint);writer('wetland_reference_overlap',wetrows)
# Cross-scenario persistence; non-probabilistic counts and thresholds.
persist=[]
for start,end in periods[1:]:
 for i in range(NN):
  for key in ('forest_to_crop_event_ha','concealed_forest_conversion_lower_bound_event_ha','pasture_to_crop_event_ha','grass_shrub_to_crop_event_ha','crop_to_forest_event_ha'):
   rr=[r for r in metrics if r['subregion']==names[i] and r['start']==start and r['end']==end];assert len(rr)==5
   val=np.array([r[key] for r in rr]);annual_pct=val/(end-start)/landarea[i]*100
   persist.append({**meta(i),'start':start,'end':end,'indicator':key,'ssp_count_positive':int((val>1e-9).sum()),'ssp_count_material_0_01pct_year_and_100ha':int(((annual_pct>=.01)&(val>=100)).sum()),'ssp_count_sensitivity_0_005pct_year_and_50ha':int(((annual_pct>=.005)&(val>=50)).sum()),'ssp_count_sensitivity_0_025pct_year_and_200ha':int(((annual_pct>=.025)&(val>=200)).sum()),'minimum_event_ha':float(val.min()),'median_event_ha':float(np.median(val)),'maximum_event_ha':float(val.max()),'minimum_pct_land_per_year':float(annual_pct.min()),'median_pct_land_per_year':float(np.median(annual_pct)),'maximum_pct_land_per_year':float(annual_pct.max())})
writer('scenario_persistence',persist)
# Contextual energy–health indicator is an observed 2024 census statistic; juxtapose
# without multiplying it by mapped changes or inferring causal effects.
stoves={r['subregion']:r for r in csv.DictReader(open(T/'UBOS_2024_cooking_stove_context.csv'))}
context=[]
for n in names[:-1]:
 for start,end in [(2020,2050),(2020,2100)]:
  rr=[r for r in metrics if r['subregion']==n and r['start']==start and r['end']==end];assert len(rr)==5
  sf=stoves[n]
  vals=[r['forest_to_crop_pct_land_per_year'] for r in rr];h=[r['concealed_pct_land_per_year'] for r in rr]
  context.append(dict(code=sf['code'],subregion=n,region=sf['region'],start=start,end=end,reference_year=2024,traditional_solid_fuel_stove_pct=sf['traditional_solid_fuel_stove_pct'],three_stone_or_open_fire_pct=sf['three_stone_or_open_fire_pct'],traditional_or_open_fire_pct=sf['traditional_or_open_fire_pct'],forest_to_crop_min_pct_land_per_year=min(vals),forest_to_crop_median_pct_land_per_year=float(np.median(vals)),forest_to_crop_max_pct_land_per_year=max(vals),concealed_median_pct_land_per_year=float(np.median(h))))
writer('energy_health_context',context)
# Separate Zhang urban endpoint comparisons. Resample native 1 km categories by
# nearest neighbour onto the 0.01-degree accounting grid; fixed model-2020 water excluded.
def zw(p):
 j=json.load(open(Q/('zhang_'+p.stem[6:]+'.json')))
 assert hashlib.sha256(p.read_bytes()).hexdigest()==j['regional_sha256']
 return gdal.Warp('',str(p),format='MEM',dstSRS=LL.ExportToWkt(),outputBounds=bounds,width=nx,height=ny,resampleAlg='near',dstNodata=0,outputType=gdal.GDT_Byte,errorThreshold=0).ReadAsArray()
zh0=zw(I/'Zhang_history_2020.tif');assert np.isin(zh0[national_frac.reshape(shape)>0],range(1,7)).all()
for scenario,forcing in [(1,'26'),(2,'45'),(3,'70'),(4,'34'),(5,'85')]:
 z={2020:zh0}
 for y in [2030,2050,2100]:z[y]=zw(I/f'Zhang_ssp{scenario}_{forcing}_{y}.tif')
 for a,b in [(2020,2030),(2020,2050),(2020,2100),(2030,2050),(2050,2100)]:
  prev,cur=z[a],z[b];ug=(prev!=4)&(prev!=6)&(prev>0)&(cur==4)
  crop=ug&(prev==1);gains=mens(W,ug);cg=mens(W,crop)
  for tag in ('dominant','majority'):
   wo=mens(ws[tag],ug)
   for i in range(NN):
    urbanrows.append({**meta(i),'urban_model':'Zhang','scenario':scenario,'forcing':forcing,'start':a,'end':b,'baseline_type':'historical simulation endpoint contrast' if a==2020 else 'future endpoint contrast','projected_new_urban_footprint_ha':gains[i],'cropland_to_urban_endpoint_ha':cg[i],'wetland_reference':tag,'urban_gain_wetland_footprint_overlap_ha':wo[i],'pct_gain_overlaps_wetland_footprint':pct(wo[i],gains[i])})
  if a==2020 and b in (2050,2100):
   rast(f'zhang_SSP{scenario}_urban_gain_{b}',np.where(land&(national_frac>0),ug.ravel().astype(np.uint8)+1,0),gdal.GDT_Byte,0)
writer('Zhang_urban_supplement',urbanrows)
qa.update({'annual_transition_margin_max_error_ha':max(changeqa),'historic_2010_2020_all_scenarios_identical':True,'urban_extent_static_in_Woodman_all_futures':True,'all_fixed_reference_cells_terrestrial_all_years':True,'annual_off_diagonal_rows':len(annual),'annual_class_rows':len(areas),'period_flow_rows':len(mats),'period_metrics_rows':len(metrics),'all_event_unique_bounds_pass':True,'wetland_reference_types':['dominant full source-cell footprint classes 8–32','aquatic-majority dominant source-cell footprint classes 8–32']})
(Q/'analysis_QA.json').write_text(json.dumps(qa,indent=2));print('DONE',json.dumps({k:v for k,v in qa.items() if k not in ('fixed_terrestrial_area_ha','native_region_polygon_area_comparison')},indent=2),flush=True)
