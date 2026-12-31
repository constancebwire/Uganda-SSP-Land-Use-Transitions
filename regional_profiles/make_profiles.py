"""Plot net land-use balances from the verified regional transition tables.
Usage from the repository root: python regional_profiles/make_profiles.py .
Areas are aggregated before calculating land shares; no spatial interpolation is performed.
See PROVENANCE.md for the documented preparation and review history."""
from pathlib import Path
import sys,pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
p=Path(__file__).parent;R=Path(sys.argv[1])
t=pd.read_csv(R/'tables/gross_net_class_summary.csv');den=pd.read_csv(R/'tables/subregional_area_QA.csv')
regs=['Central','Eastern','Northern','Western']
names=['Urban','Cropland','Pasture/rangeland','Managed forest','Unmanaged forest','Grass/shrubland','Sparse / bare']
codes=[11,22,33,441,442,55,66]
colors=['#aa5651','#edca61','#b17c42','#239d8f','#184e60','#91c57b','#b8b2a9']
scens=['SSP1–2.6','SSP2–4.5','SSP3–7.0','SSP4–6.0','SSP5–8.5']
d=den[den.region.isin(regs)].copy();d['fixed_land_ha']=d.fixed_2020_terrestrial_km2*100
assert len(d)==17
u=t[(t.start==2020)&(t.end.isin([2030,2050,2100]))&(t.scenario.isin(range(1,6)))&t.region.isin(regs)].copy()
u=u.merge(d[['subregion','fixed_land_ha']],on='subregion',validate='many_to_one')
u['net_pp']=100*u.net_ha/u.fixed_land_ha
assert np.max(abs(u.net_pp-u.net_pct_fixed_land))<1e-8
assert set(u.class_code)==set(codes)
s=u.groupby(['region','scenario','start','end','class_code','land_class'],as_index=False)[['start_area_ha','end_area_ha','gain_event_ha','loss_event_ha','net_ha','gross_event_ha']].sum()
s=s.merge(d.groupby('region',as_index=False).fixed_land_ha.sum(),on='region',validate='many_to_one')
s['net_pp']=100*s.net_ha/s.fixed_land_ha
for a,col in [(u,'subregion'),(s,'region')]:assert a.groupby([col,'scenario','end']).net_ha.sum().abs().max()<1e-4
u.to_csv(p/'Subregion_land_balances.csv',index=False);s.to_csv(p/'Broad_region_land_balances.csv',index=False)
with pd.ExcelWriter(p/'Regional_land_change_by_SSP.xlsx',engine='openpyxl') as w:
 for tab,df in [('Broad_region_all_periods',s),('17_subregions_all_periods',u)]:
  df.to_excel(w,sheet_name=tab,index=False);ws=w.sheets[tab];ws.freeze_panes='A2';ws.auto_filter.ref=ws.dimensions
  for col in ws.columns:ws.column_dimensions[col[0].column_letter].width=min(max(13,len(str(col[0].value))+3),30)
 # Wide 2050 overview with explicit zeros and 5 separate SSP columns.
 for label,table,key in [('Broad_2050_net_pp',s,'region'),('Subregion_2050_net_pp',u,'subregion')]:
  wide=table[table.end.eq(2050)].pivot(index=['region']+([key] if key!='region' else [])+['land_class'],columns='scenario',values='net_pp')
  wide.columns=scens;wide=wide.reset_index();wide.to_excel(w,sheet_name=label,index=False);ws=w.sheets[label];ws.freeze_panes='D2';ws.auto_filter.ref=ws.dimensions
  for col in ws.columns:ws.column_dimensions[col[0].column_letter].width=23
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'svg.fonttype':'none'})
legend=[Patch(facecolor=c,label=n) for n,c in zip(names,colors)]
def plot(ax,df,tit,lim):
 a=df.pivot(index='scenario',columns='class_code',values='net_pp').loc[range(1,6),codes].to_numpy()
 pos=np.zeros(5);neg=np.zeros(5);y=np.arange(5)
 for j,(label,c) in enumerate(zip(names,colors)):
  v=a[:,j];posv=np.maximum(v,0);negv=np.minimum(v,0)
  ax.barh(y,posv,left=pos,height=.67,color=c,edgecolor='white',linewidth=.3)
  ax.barh(y,negv,left=neg,height=.67,color=c,edgecolor='white',linewidth=.3)
  pos+=posv;neg+=negv
 ax.axvline(0,color='#303030',lw=.8);ax.set_yticks(y,scens,fontsize=9);ax.invert_yaxis();ax.set_xlim(-lim,lim);ax.set_title(tit,fontweight='bold',loc='left',fontsize=12)
 ax.grid(axis='x',alpha=.18);ax.set_axisbelow(True);ax.tick_params(axis='y',length=0);ax.set_xlabel('Net change (percentage points)')
def max_lim(df,key):
 x=df.assign(positive=np.maximum(df.net_pp,0)).groupby([key,'scenario']).positive.sum().max()
 return max(1,int(np.ceil(x/5))*5)
def save(fig,name):
 for fmt in ['png','tiff','svg']:
  fig.savefig(p/(name+'.'+fmt),dpi=600 if fmt=='tiff' else 180,facecolor='white',**({'pil_kwargs':{'compression':'tiff_lzw'}} if fmt=='tiff' else {}))
 plt.close(fig)
b=s[s.end.eq(2050)];lim=max_lim(b,'region')
fig,axes=plt.subplots(2,2,figsize=(11,6.6))
for r,ax in zip(regs,axes.flat):plot(ax,b[b.region.eq(r)],r,lim)
fig.suptitle('Land-use balances across Uganda’s four regions, 2020–2050',fontweight='bold',fontsize=15,y=.985)
fig.legend(handles=legend,loc='lower center',bbox_to_anchor=(.5,.025),ncol=4,frameon=False)
fig.text(.5,.005,'Losses to the left; gains to the right. Fixed 2020 terrestrial area; regional stocks summed before calculating shares.',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.13,1,.95));save(fig,'Fig6_four_region_land_balances')
v=u[u.end.eq(2050)];lim=max_lim(v,'subregion')
for region in regs:
 ns=d[d.region.eq(region)].subregion.tolist();n=len(ns)
 fig,axes=plt.subplots(int(np.ceil(n/2)),2,figsize=(11,3.0*int(np.ceil(n/2))+1.1),squeeze=False)
 for i,ax in enumerate(axes.flat):
  if i>=n:ax.axis('off');continue
  name=ns[i];plot(ax,v[v.subregion.eq(name)],name,lim)
 fig.suptitle(f'{region} Uganda: land-use balances by subregion, 2020–2050',fontweight='bold',fontsize=15,y=.985)
 fig.legend(handles=legend,loc='lower center',bbox_to_anchor=(.5,.024),ncol=4,frameon=False)
 fig.text(.5,.005,'Shared scale across 17 subregions. Net stock change, not gross transition area or a local prediction.',ha='center',fontsize=9)
 fig.tight_layout(rect=(0,.105,1,.95));save(fig,f'FigS{10+regs.index(region)}_{region.lower()}_subregional_balances')
print('Regions:',len(s), 'Subregional rows:',len(u),'2050 common broad scale:',max_lim(b,'region'),'subregion scale:',lim)
