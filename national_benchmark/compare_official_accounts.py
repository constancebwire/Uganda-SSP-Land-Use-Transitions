#!/usr/bin/env python3
"""Compare nominal 2010/2015 historical stocks against Uganda's official land accounts.
Run alongside the editable research package. Source table data are transcribed in
official_account_stocks.csv and official_bilateral_exchange.csv with exact page references.
Uses original historical rasters and 10x10 fractional geographic accounting.
"""
from pathlib import Path
import csv, json, hashlib, re
from collections import defaultdict
import numpy as np
from osgeo import gdal,ogr,osr
from pyproj import Geod
R=Path(__file__).resolve().parent
P=R.parent
S=R/'National_land_accounts_2019.txt'
gdal.UseExceptions();ogr.UseExceptions()
URL='https://www.ubos.org/wp-content/uploads/publications/11_2019UG_Physical_National_Land_accounts_Tech_Report_V9.pdf'
classes=['Broadleaved plantation','Coniferous plantation','THF well stocked','THF low stocked','Woodland','Bushland','Grassland','Wetland','Small-scale farmland','Commercial farmland','Built-up area','Open water','Impediments']
def read(p):return list(csv.DictReader(open(p,newline='',encoding='utf-8-sig')))
def write(name,rows):
 with (R/name).open('w',newline='',encoding='utf-8') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if S.exists():
 pages=S.read_text().split('\f')
 page_map={'Uganda':284,'Central':125,'Eastern':127,'Northern':129,'Western':132}
 num=re.compile(r'(?<![\w.])[\d,]+')
 raw=[]
 for region,pageno in page_map.items():
  page=pages[pageno-1]
  lines=page.splitlines()
  if region=='Uganda':
   o=next(l for l in lines if l.startswith('Opening stock (1st Jan 2010)'))
   c=next(l for l in lines if l.startswith('Closing stock (31st Dec. 2014)'))
   opening=[int(n.replace(',','')) for n in num.findall(o.split('2010)')[1])]
   closing=[int(n.replace(',','')) for n in num.findall(c.split('2014)')[1])]
  else:
   k=next(i for i,l in enumerate(lines) if 'Jan. 2010' in l)
   o=lines[k-1]
   if region=='Northern':
    c=next(l for l in lines[k:] if l.startswith('Closing stock'))
    c=c.replace('Closing stock','',1)
   else:
    k2=next(i for i,l in enumerate(lines[k:],k) if 'Dec. 2014' in l);c=lines[k2-1]
   opening=[int(n.replace(',','')) for n in num.findall(o)]
   closing=[int(n.replace(',','')) for n in num.findall(c)]
  assert len(opening)==len(closing)==13,(region,opening,closing)
  for cls,a,b in zip(classes,opening,closing):
   raw.append({'region':region,'official_class':cls,'opening_2010_ha':a,'closing_2015_ha':b,'net_ha':b-a,'source_table':'Annex 2' if region=='Uganda' else 'Table 3.'+str(['Central','Eastern','Northern','Western'].index(region)+1),'printed_page':pageno-27,'pdf_page':pageno,'source_url':URL+f'#page={pageno}'})
 write('official_account_stocks.csv',raw)
 # Table 2.6 printed p22 (PDF page49). Visually checked ten farmland-row/forest-column cells and reciprocal cells.
 small=[-11757,-10489,10480,28340,144090]
 comm=[-297,28,734,474,11252]
 ex=[]
 for farmland,vals in [('Small-scale farmland',small),('Commercial farmland',comm)]:
  for forest,v in zip(classes[:5],vals):
   ex.append({'receiving_farmland_class':farmland,'paired_forest_class':forest,'net_forest_to_farmland_ha':v,'sign_convention':'positive = net forest-to-farmland exchange; negative = net farmland-to-forest','source_table':'Table 2.6','printed_page':22,'pdf_page':49,'source_url':URL+'#page=49'})
 write('official_bilateral_exchange.csv',ex)
else:
 raw=read(R/'official_account_stocks.csv')
ex=read(R/'official_bilateral_exchange.csv')
official=defaultdict(float)
for r in raw:
 region=r['region'];cls=r['official_class']
 group='Combined forest' if cls in classes[:5] else ('Cropland/farmland' if cls in classes[8:10] else None)
 if group:
  for y,k in [(2010,'opening_2010_ha'),(2015,'closing_2015_ha')]:official[region,y,group]+=float(r[k])
# Regional totals cross-check. Source tables are rounded to the nearest hectare.
for y in (2010,2015):
 for cls in ('Combined forest','Cropland/farmland'):
  res=sum(official[r,y,cls] for r in ('Central','Eastern','Northern','Western'))
  assert abs(res-official['Uganda',y,cls])<20,(res,official['Uganda',y,cls])
model=defaultdict(float)
for r in read(P/'tables/annual_class_area.csv'):
 if r['scenario']=='0' and r['year'] in ('2010','2015') and r['class_code'] in ('22','441','442'):
  region='Uganda' if r['region']=='National' else r['region']
  grp='Cropland/farmland' if r['class_code']=='22' else 'Combined forest'
  model[region,int(r['year']),grp]+=float(r['area_ha'])
rows=[]
for region in ('Uganda','Central','Eastern','Northern','Western'):
 for cls in ('Combined forest','Cropland/farmland'):
  a,b=official[region,2010,cls],official[region,2015,cls];c,d=model[region,2010,cls],model[region,2015,cls]
  rows.append({'region':region,'broad_class':cls,'official_2010_ha':a,'official_2015_ha':b,'official_net_ha':b-a,'official_pct_change_from_own_2010':100*(b-a)/a,'model_2010_ha':c,'model_2015_ha':d,'model_net_ha':d-c,'model_pct_change_from_own_2010':100*(d-c)/c,'net_direction_agreement':bool(np.sign(b-a)==np.sign(d-c))})
write('national_regional_benchmark.csv',rows)
# Direct 2010-to-2015 endpoint net bilateral exchange; not cumulative annual forest-to-crop events.
d=gdal.Open(str(next((P/'inputs').glob('Woodman_SSP1_*country-f*.tif'))))
gt=d.GetGeoTransform();nx,ny=d.RasterXSize,d.RasterYSize
assert d.GetRasterBand(1).GetDescription()=='2010' and d.GetRasterBand(6).GetDescription()=='2015' and d.GetRasterBand(11).GetDescription()=='2020'
a=d.GetRasterBand(1).ReadAsArray();b=d.GetRasterBand(6).ReadAsArray();ref=d.GetRasterBand(11).ReadAsArray()
bd=ogr.Open(str(P/'inputs/UBOS_2024_subregions.gpkg'));u=bd.GetLayerByName('national_union')
p=gdal.GetDriverByName('MEM').Create('',nx*10,ny*10,1,gdal.GDT_Byte);p.SetGeoTransform((gt[0],gt[1]/10,0,gt[3],0,gt[5]/10));p.SetProjection(d.GetProjection());gdal.RasterizeLayer(p,[1],u,burn_values=[1])
frac=p.ReadAsArray().reshape(ny,10,nx,10).mean(axis=(1,3))
geod=Geod(ellps='WGS84')
cellha=np.array([abs(geod.polygon_area_perimeter([gt[0],gt[0]+gt[1],gt[0]+gt[1],gt[0]],[gt[3]+j*gt[5],gt[3]+j*gt[5],gt[3]+(j+1)*gt[5],gt[3]+(j+1)*gt[5]])[0])/10000 for j in range(ny)])
w=frac*cellha[:,None]*np.isin(ref,[11,22,33,441,442,55,66])
forest=[441,442]
for y,z in [(2010,a),(2015,b)]:
 assert abs(float(w[np.isin(z,forest)].sum())-model['Uganda',y,'Combined forest'])<0.01
 assert abs(float(w[z==22].sum())-model['Uganda',y,'Cropland/farmland'])<0.01
f=float(w[np.isin(a,forest)&(b==22)].sum());c=float(w[(a==22)&np.isin(b,forest)].sum())
official_pair=sum(float(x['net_forest_to_farmland_ha']) for x in ex)
write('matched_endpoint_exchange.csv',[{'source':'Uganda physical land accounts Table 2.6','period':'2010–2015','forest_to_farmland_gross_endpoint_ha':'','farmland_to_forest_gross_endpoint_ha':'','net_forest_to_farmland_ha':official_pair,'note':'Signed sum of 10 bilateral net cells. Gross paired flows not available in Table 2.6.'},{'source':'Woodman/HILDA+ reconstruction','period':'2010–2015','forest_to_farmland_gross_endpoint_ha':f,'farmland_to_forest_gross_endpoint_ha':c,'net_forest_to_farmland_ha':f-c,'note':'Net bilateral beginning-to-end exchange; fixed 2020 terrestrial mask. Not cumulative annual events.'}])
report={'source_url':URL,'official_report_sha256':hashlib.sha256((R/'National_land_accounts_2019.pdf').read_bytes()).hexdigest() if (R/'National_land_accounts_2019.pdf').exists() else None,'national_and_four_region_pairs':len(rows),'regional_directions_agree':sum(x['net_direction_agreement'] for x in rows if x['region']!='Uganda'),'regional_direction_pairs':8,'official_net_bilateral_ha':official_pair,'model_net_bilateral_ha':f-c,'model_gross_forest_to_crop_endpoint_ha':f,'model_gross_crop_to_forest_endpoint_ha':c,'official_class_coverage':'plantation and tropical high forest and woodland; mixed small-scale and commercial farmland; classes not identical to model','geometry_note':'Official 2019 account uses historical geography; comparison uses broad regional labels and does not assert pixel or boundary equivalence. Source report stock opening 1 January 2010 and closing 31 December 2014 are described as nominal 2010–2015.','field_validation':'Official source maps incorporate field ground-truthing, but our comparison of aggregated results is not independent local predictive validation.'}
(R/'benchmark_QA.json').write_text(json.dumps(report,indent=2))
for r in rows:print(r['region'],r['broad_class'],round(r['official_net_ha']),round(r['model_net_ha']),round(r['official_pct_change_from_own_2010'],2),round(r['model_pct_change_from_own_2010'],2),r['net_direction_agreement'])
print(report)
