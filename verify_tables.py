"""Reconcile released CSV arithmetic without GIS or third-party packages."""
from pathlib import Path
from collections import defaultdict
import csv,json
R=Path(__file__).resolve().parent
T=R/'tables';A=R/'audit';checks=0;greatest=0.0
def read(n,folder=T):return list(csv.DictReader(open(folder/n,encoding='utf-8-sig',newline='')))
def cmp(a,b,label):
 global checks,greatest
 a=float(a);b=float(b);err=abs(a-b);checks+=1;greatest=max(greatest,err)
 assert err<1e-4,(label,a,b,err)
stock={(x['subregion'],int(x['scenario']),int(x['year']),int(x['class_code'])):float(x['area_ha']) for x in read('annual_class_area.csv')}
def st(n,s,y,c):return stock[n,0 if y<=2020 else s,y,c]
flow=defaultdict(float)
for x in read('annual_off_diagonal_transitions.csv'):
 flow[x['subregion'],int(x['scenario']),int(x['start_year']),int(x['from_code']),int(x['to_code'])]+=float(x['transition_ha'])
codes=(11,22,33,441,442,55,66);names=sorted({n for n,_,_,_ in stock})
for n in names:
 for s,s0,s1 in [(0,2010,2020)]+[(s,2020,2100) for s in range(1,6)]:
  for y in range(s0,s1):
   for j in codes:
    g=sum(flow[n,s,y,i,j] for i in codes if i!=j);l=sum(flow[n,s,y,j,k] for k in codes if k!=j)
    cmp(g-l,st(n,s,y+1,j)-st(n,s,y,j),(n,s,y,j,'annual balance'))
cum={}
for x in read('cumulative_transition_matrices.csv'):
 n,s,b,e,i,j=x['subregion'],int(x['scenario']),int(x['start']),int(x['end']),int(x['from_code']),int(x['to_code'])
 v=float(x['cumulative_transition_event_ha']);cum[n,s,b,e,i,j]=v
 cmp(v,sum(flow[n,s,y,i,j] for y in range(b,e)),(n,s,b,e,i,j,'cumulative'))
end=defaultdict(float)
for x in read('endpoint_transition_matrices.csv'):
 n,s,b,e,i,j=x['subregion'],int(x['scenario']),int(x['start']),int(x['end']),int(x['from_code']),int(x['to_code'])
 end[n,s,b,e,i,j]=float(x['endpoint_area_ha'])
for x in read('gross_net_class_summary.csv'):
 n,s,b,e,j=x['subregion'],int(x['scenario']),int(x['start']),int(x['end']),int(x['class_code'])
 g=sum(cum[n,s,b,e,i,j] for i in codes if i!=j);l=sum(cum[n,s,b,e,j,k] for k in codes if k!=j)
 cmp(g,x['gain_event_ha'],'gain');cmp(l,x['loss_event_ha'],'loss');cmp(g-l,x['net_ha'],'net')
 cmp(g+l,x['gross_event_ha'],'gross');cmp(g+l-abs(g-l),x['offsetting_event_ha'],'offsetting')
 cmp(st(n,s,b,j),sum(end[n,s,b,e,j,k] for k in codes),'endpoint row margin')
 cmp(st(n,s,e,j),sum(end[n,s,b,e,k,j] for k in codes),'endpoint column margin')
for x in read('concealed_forest_conversion.csv'):
 n,s,b,e=x['subregion'],int(x['scenario']),int(x['start']),int(x['end'])
 f=sum(cum[n,s,b,e,k,22] for k in (441,442))
 delta=st(n,s,e,22)-st(n,s,b,22)
 cmp(f,x['forest_to_crop_event_ha'],'F');cmp(max(0,f-max(0,delta)),x['concealed_forest_conversion_lower_bound_event_ha'],'H')
 assert -1e-5<=float(x['unique_forest_to_crop_area_ha'])<=f+1e-5
for x in read('wetland_reference_overlap.csv'):
 v=float(x['unique_crop_gain_wetland_overlap_ha']);assert 0<=v<=min(float(x['unique_crop_gain_area_ha']),float(x['reference_footprint_ha']))+1e-5
for x in read('global_f_footprint_overlap.csv',A):
 i,u,a,b=(float(x[k]) for k in ('intersection_unique_ha','union_unique_ha','country_f_unique_ha','global_f_unique_ha'))
 cmp(a+b-i,u,'footprint union')
 if u:cmp(i/u,x['jaccard'],'Jaccard')
 else:assert x['jaccard']==''
out={'comparisons':checks,'max_absolute_residual':greatest,'all_pass':True,'scope':'Arithmetic consistency of released tables; not a new spatial or predictive validation.'}
(A/'table_reconciliation_QA.json').write_text(json.dumps(out,indent=2))
print(out)
