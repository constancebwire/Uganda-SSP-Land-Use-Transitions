#!/usr/bin/env python3
"""Render the census index, annual land-use trajectories, accounting charts, and selected endpoint maps."""
from pathlib import Path
import csv,shutil
import numpy as np
from osgeo import gdal,ogr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'svg.fonttype':'none','ps.fonttype':42})
from matplotlib.colors import ListedColormap,BoundaryNorm,TwoSlopeNorm
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
R=Path(__file__).resolve().parent;T=R/'tables';A=R/'analysis';F=R/'revised_figures';F.mkdir(exist_ok=True)
for folder in ['vector_charts','editable_figures']:(R/folder).mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#222222','xtick.color':'#333333','ytick.color':'#333333','savefig.facecolor':'white','axes.titleweight':'bold','axes.titlepad':6})
sc=['SSP1–2.6','SSP2–4.5','SSP3–7.0','SSP4–6.0','SSP5–8.5'];short=['SSP1','SSP2','SSP3','SSP4','SSP5']
sc_col=['#0072B2','#D55E00','#009E73','#9B5BA5','#B17C00'];styles=['-','--','-.',':',(0,(4,1,1,1))]
regcol={'Central':'#d99d57','Eastern':'#83a664','Northern':'#85b9d1','Western':'#a995c4'}
ds=ogr.Open(str(R/'inputs/UBOS_2024_subregions.gpkg'));ly=ds.GetLayerByName('subregions_analysis')
units=sorted([(f['code'],f['subregion'],f['region'],f.GetGeometryRef().Clone()) for f in ly]);names=[u[1] for u in units];regions=[u[2] for u in units]
def rows(n,loc=T):return list(csv.DictReader(open(loc/n,newline='')))
def num(x):return float(x)
def save(fig,n):
 fig.savefig(R/'editable_figures'/(n+'.svg'),dpi=600,bbox_inches='tight',pad_inches=.05)
 if not n.startswith(('Fig1_','FigS8_')):fig.savefig(R/'vector_charts'/(n+'.eps'),dpi=600,bbox_inches='tight',pad_inches=.05)
 fig.savefig(F/(n+'.tif'),dpi=600,bbox_inches='tight',pad_inches=.05,pil_kwargs={'compression':'tiff_lzw'});fig.savefig(F/(n+'.png'),dpi=200,bbox_inches='tight',pad_inches=.05);plt.close(fig)
def polys(g):
 if g.GetGeometryName()=='POLYGON':yield g
 else:
  for i in range(g.GetGeometryCount()):yield from polys(g.GetGeometryRef(i))
def border(ax,fill=False,lw=.48):
 for _,n,r,g in units:
  for p in polys(g):
   xy=np.array(p.GetGeometryRef(0).GetPoints());ax.fill(xy[:,0],xy[:,1],facecolor=regcol[r] if fill else 'none',edgecolor='#535859',linewidth=lw,zorder=1 if fill else 3)
def basemap(ax):
 ax.set_xlim(29.40,35.19);ax.set_ylim(-1.82,4.35);ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([])
 for sp in ax.spines.values():sp.set_visible(False)
def load(p):
 d=gdal.Open(str(p));g=d.GetGeoTransform();a=d.ReadAsArray();ext=(g[0],g[0]+d.RasterXSize*g[1],g[3]+d.RasterYSize*g[5],g[3]);return a,ext
hist,extent=load(A/'woodman_historical_2020.tif')
# Figure 1: census subregions and model water mask.
fg,ax=plt.subplots(figsize=(6.45,6.3));border(ax,True,.65);water=np.where(hist==77,1,np.nan)
ax.imshow(water,extent=extent,cmap=ListedColormap(['#d0e7f2']),vmin=1,vmax=1,interpolation='nearest',zorder=2);border(ax,False,.55);basemap(ax)
pos={'Kampala':(32.93,.11),'Buganda':(31.48,.57),'Madi':(31.35,3.55),'West Nile':(30.70,2.4),'Acholi':(32.82,3.18),'Lango':(32.95,2.07),'Karamoja':(34.15,2.5),'Teso':(33.67,1.52),'Busoga':(33.35,.72),'Bugisu':(34.52,.92),'Bukedi':(34.48,.34),'Sebei':(34.72,1.53),'Ankole':(30.65,-.57),'Kigezi':(29.82,-1.03),'Bunyoro':(31.15,1.69),'Tooro':(30.55,.65),'Rwenzori':(29.75,.08)}
for _,n,r,g in units:
 p=g.PointOnSurface();xx,yy=pos[n];ax.annotate(n,(p.GetX(),p.GetY()),(xx,yy),ha='center',va='center',fontsize=8,arrowprops=dict(arrowstyle='-',lw=.45,color='#444'),bbox=dict(fc='white',ec='none',alpha=.83,pad=.5))
ax.text(33.0,-.8,'Lake Victoria',color='#476a7d',ha='center',fontsize=9,fontstyle='italic')
ax.annotate('N',(34.85,4.13),(34.85,3.75),arrowprops=dict(arrowstyle='-|>',lw=1),ha='center');ax.plot([29.66,30.56],[-1.74,-1.74],color='black',lw=2);ax.text(30.11,-1.66,'~100 km',ha='center',fontsize=7.5)
ax.legend(handles=[Patch(fc=c,label=n) for n,c in regcol.items()]+[Patch(fc='#d0e7f2',label='Model water')],loc='lower center',bbox_to_anchor=(.5,-.06),ncol=5,frameon=False,fontsize=8)
save(fg,'Fig1_subregion_index')
# Figure 2: annual trajectories, maintain true annual steps.
st=rows('annual_class_area.csv');nat=[r for r in st if r['subregion']=='Uganda']
fg,axs=plt.subplots(2,3,figsize=(10,5.6));titles=[('22','Cropland'),('441','Managed forest'),('442','Unmanaged forest'),('33','Pasture / rangeland'),('55','Grass / shrubland'),('11','Urban')]
for ax,(c,title) in zip(axs.ravel(),titles):
 hist_r=sorted([r for r in nat if r['scenario']=='0' and r['class_code']==c],key=lambda r:int(r['year']))
 init=num(hist_r[-1]['area_ha'])/1e6
 ax.axvspan(2020,2100,color='#f4f4f2',zorder=0);ax.axvline(2020,color='#a5a5a0',lw=.8,zorder=1)
 ax.plot([int(r['year']) for r in hist_r],[num(r['area_ha'])/1e6 for r in hist_r],color='#151515',lw=1.8,zorder=5,label='Reconstruction',drawstyle='steps-post')
 for j in range(5):
  v=sorted([r for r in nat if r['scenario']==str(j+1) and r['class_code']==c],key=lambda r:int(r['year']))
  xx=[2020]+[int(r['year']) for r in v];yy=[init]+[num(r['area_ha'])/1e6 for r in v]
  ax.plot(xx,yy,color=sc_col[j],ls=styles[j],lw=1.6,label=sc[j],drawstyle='steps-post')
 ax.set_title(title,loc='left');ax.set_xticks([2010,2020,2050,2100]);ax.tick_params(axis='x',rotation=30,labelsize=7.7)
 ax.grid(axis='y',color='#e0e0df',lw=.6);ax.yaxis.set_major_locator(MaxNLocator(4))
 ax.set_xlim(2009,2102);ax.set_ylabel('Million ha')
 if c=='11':ax.text(.5,.12,'Urban extent held constant\nby the source model',transform=ax.transAxes,ha='center',fontsize=8,color='#555555')
handles=[Line2D([0],[0],color='#151515',lw=1.8,label='2010–2020 reconstruction')]+[Line2D([0],[0],color=sc_col[j],ls=styles[j],lw=1.7,label=sc[j]) for j in range(5)]
fg.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.005),ncol=3,frameon=False,fontsize=8.5);fg.subplots_adjust(bottom=.20,top=.96,wspace=.31,hspace=.53)
save(fg,'Fig2_land_use_trajectories')
# Figure S8: endpoint change maps, mutually exclusive priority to crop transitions.
# Classification: 0 outside, 1 stable land, 2 water, 3 crop gain from nonforest,
# 4 forest-to-crop endpoint, 5 crop loss, 6 unmanaged-to-managed forest,
# 7 other managed forest gain, 8 other unmanaged forest loss, 9 other change.
palette={1:('#eceee9','Unchanged land'),2:('#c9e2f1','Water'),3:('#d6a54d','Other → cropland'),4:('#9b522a','Forest → cropland'),5:('#be4562','Cropland → other'),6:('#7256a5','Unmanaged → managed forest'),7:('#25805f','Other → managed forest'),8:('#a87c43','Unmanaged forest → other'),9:('#b1b8bf','Other transitions')}
def trans(a,b):
 d=np.zeros_like(a,dtype=np.uint8);valid=np.isin(a,[11,22,33,441,442,55,66])&np.isin(b,[11,22,33,441,442,55,66])
 d[valid]=1;d[(a==77)&(b==77)]=2
 changed=valid&(a!=b);d[changed]=9
 d[changed&(a==442)&(b!=441)&(b!=22)]=8
 d[changed&(b==441)&(a!=442)&(a!=22)]=7
 d[changed&(a==442)&(b==441)]=6
 d[changed&(a==22)]=5
 d[changed&(b==22)&~np.isin(a,[441,442])]=3
 d[changed&(b==22)&np.isin(a,[441,442])]=4
 return d
def write_map(nm,data):
 src=gdal.Open(str(A/'woodman_historical_2020.tif'));d=gdal.GetDriverByName('GTiff').Create(str(A/nm),src.RasterXSize,src.RasterYSize,1,gdal.GDT_Byte,options=['TILED=YES','COMPRESS=DEFLATE']);d.SetGeoTransform(src.GetGeoTransform());d.SetProjection(src.GetProjection());d.GetRasterBand(1).SetNoDataValue(0);d.GetRasterBand(1).WriteArray(data);d=None
fg,axs=plt.subplots(2,3,figsize=(9,7.7));cmap=ListedColormap([c for c,n in palette.values()]);norm=BoundaryNorm(np.arange(.5,10.5),9)
a,_=load(A/'woodman_historical_2010.tif')
for i,ax in enumerate(axs.ravel()):
 if i==0:change=trans(a,hist);title='2010–2020 (reconstruction)';fn='woodman_endpoint_change_historical_2010_2020.tif'
 else:
  b,_=load(A/f'woodman_SSP{i}_2050.tif');change=trans(hist,b);title=sc[i-1]+' | 2020–2050';fn=f'woodman_endpoint_change_SSP{i}_2020_2050.tif'
 write_map(fn,change);ax.imshow(np.where(change>0,change,np.nan),extent=extent,cmap=cmap,norm=norm,interpolation='nearest');border(ax,False,.38);basemap(ax);ax.plot([29.68,30.58],[-1.66]*2,color='#303030',lw=1);ax.text(30.70,-1.7,'≈100 km',fontsize=6.9);ax.set_title(title,fontsize=9.4)
fg.legend(handles=[Patch(fc=c,ec='#999999' if i in (1,2) else 'none',lw=.35,label=n) for i,(c,n) in palette.items()],loc='lower center',ncol=3,frameon=False,bbox_to_anchor=(.5,.005),fontsize=8.4)
fg.subplots_adjust(bottom=.12,wspace=.055,hspace=.15,top=.96)
save(fg,'FigS8_endpoint_change_maps')
# Fig. 4: two concise accounting diagrams with left losses, right gains.
m=rows('concealed_forest_conversion.csv');p=[next(r for r in m if r['subregion']=='Uganda' and r['scenario']==str(i) and r['start']=='2020' and r['end']=='2050') for i in range(1,6)]
y=np.arange(5)
gain=np.array([num(r['crop_gross_gain_event_ha'])/1000 for r in p]);loss=np.array([num(r['crop_gross_loss_event_ha'])/1000 for r in p]);net=np.array([num(r['crop_net_ha'])/1000 for r in p])
fc=np.array([num(r['forest_to_crop_event_ha'])/1000 for r in p]);h=np.array([num(r['concealed_forest_conversion_lower_bound_event_ha'])/1000 for r in p])
fg,axs=plt.subplots(1,2,figsize=(9,3.75),gridspec_kw={'width_ratios':[1.45,1]})
ax=axs[0];ax.barh(y,-loss,color='#b95b6a',height=.58,label='Gross loss');ax.barh(y,gain,color='#d1a342',height=.58,label='Gross gain');ax.scatter(net,y,marker='D',s=30,c='#171717',zorder=5,label='Net change');ax.axvline(0,color='#333333',lw=.8);ax.set_yticks(y,short);ax.invert_yaxis();ax.set_xlim(-90,69);ax.set_xlabel('Thousand ha of transition events');ax.set_title('(a) Cropland gains and losses',loc='left');ax.grid(axis='x',lw=.5,color='#dededc',zorder=0);ax.set_axisbelow(True)
for j in range(5):
 if loss[j]>=3:ax.text(-loss[j]-1,j,f'{loss[j]:.1f}',ha='right',va='center',fontsize=7.8)
 if gain[j]>=3:ax.text(gain[j]+1,j,f'{gain[j]:.1f}',ha='left',va='center',fontsize=7.8)
ax.legend(loc='lower center',bbox_to_anchor=(.5,-.39),ncol=3,frameon=False,fontsize=8)
ax=axs[1];ax.barh(y,h,color='#266b50',height=.58,label='Excess over net expansion (H)');ax.barh(y,fc-h,left=h,color='#a2c6ad',height=.58,label='Remaining events');ax.set_yticks(y,short);ax.invert_yaxis();ax.set_xlabel('Thousand ha of transition events');ax.set_title('(b) Forest → cropland',loc='left');ax.set_xlim(0,6.1);ax.grid(axis='x',lw=.5,color='#dededc');ax.set_axisbelow(True)
for j,v in enumerate(fc):ax.text(v+.10,j,f'{v:.2f}',va='center',fontsize=8)
ax.legend(loc='lower center',bbox_to_anchor=(.5,-.39),ncol=1,frameon=False,fontsize=8);fg.subplots_adjust(bottom=.30,wspace=.37,top=.88,left=.09,right=.98)
save(fg,'Fig4_gross_net_accounting')
# Figure 5: actual regional net changes. Explicit blank near-zero, numerical labels
# on conspicuous changes; panel-specific scales.
g=rows('gross_net_class_summary.csv');dd={(r['subregion'],int(r['scenario']),int(r['class_code'])):num(r['net_pct_fixed_land']) for r in g if r['start']=='2020' and r['end']=='2050'}
fg,axs=plt.subplots(1,3,figsize=(9.4,6.8),sharey=True)
cmap=plt.get_cmap('BrBG').copy();cmap.set_bad('#f1f1ef')
for ax,cc,title in zip(axs,[22,441,442],['(a) Cropland','(b) Managed forest','(c) Unmanaged forest']):
 v=np.array([[dd[(nm,s,cc)] for s in range(1,6)]for nm in names]);scale=max(abs(v.min()),abs(v.max()));norm=TwoSlopeNorm(vmin=-scale,vcenter=0,vmax=scale)
 masked=np.ma.masked_where(abs(v)<.05,v)
 im=ax.pcolormesh(np.arange(6)-.5,np.arange(18)-.5,masked,cmap=cmap,norm=norm,shading='flat');ax.set_ylim(16.5,-.5);ax.set_xlim(-.5,4.5)
 ax.set_xticks(np.arange(5),['1','2','3','4','5']);ax.set_xlabel('SSP');ax.set_title(title,loc='left',fontsize=10)
 ax.set_yticks(np.arange(17),names);ax.tick_params(axis='y',labelsize=9,length=0)
 for i in range(17):
  for j in range(5):
   if abs(v[i,j])>=.05:
    ax.text(j,i,f'{v[i,j]:+.1f}',ha='center',va='center',fontsize=7.4,color='white' if abs(v[i,j])>scale*.67 else '#18322a')
 for k in [1.5,6.5,11.5]:ax.axhline(k,color='white',lw=2.1)
 cb=fg.colorbar(im,ax=ax,orientation='horizontal',pad=.087,shrink=.86,label='Change (percentage points)');cb.solids.set_rasterized(False)
fg.text(.52,.035,'Grey indicates changes smaller than 0.05 percentage points in magnitude. Panel scales differ.',ha='center',fontsize=8.2)
fg.subplots_adjust(left=.15,right=.98,wspace=.12,bottom=.15,top=.93)
save(fg,'Fig5_regional_land_balance')
# Figure 8: distinguish main cooking technologies and compare with scenario range
# on unmanaged-forest net change. No regression, dual-axis or composite index.
c=rows('UBOS_2024_cooking_stove_context.csv');cr={r['subregion']:r for r in c}
trad=np.array([num(cr[n]['traditional_solid_fuel_stove_pct']) for n in names]);openfire=np.array([num(cr[n]['three_stone_or_open_fire_pct']) for n in names]);v=np.array([[dd[(n,s,442)] for s in range(1,6)] for n in names]);yy=np.arange(17)
fg,axs=plt.subplots(1,2,figsize=(8.75,6.15),sharey=True,gridspec_kw={'width_ratios':[1.2,1]})
ax=axs[0];ax.barh(yy,trad,color='#9a754c',height=.68,label='Traditional solid-fuel stove');ax.barh(yy,openfire,left=trad,color='#d9b979',height=.68,label='Three-stone / open fire');ax.set_yticks(yy,names);ax.invert_yaxis();ax.set_xlim(0,103);ax.set_xlabel('Households (%)');ax.set_title('(a) Main cooking stove, 2024',loc='left')
for i,vv in enumerate(trad+openfire):ax.text(vv+1,i,f'{vv:.0f}',va='center',fontsize=8)
ax.axvline(85.69,color='#555',ls='--',lw=.9,label='National combined share (85.69%)');ax.legend(loc='lower center',bbox_to_anchor=(.5,-.23),ncol=1,frameon=False,fontsize=8)
ax=axs[1];ax.hlines(yy,v.min(1),v.max(1),color='#777b7a',lw=1.8);ax.scatter(np.median(v,axis=1),yy,c='#166672',s=32,edgecolor='#363e39',linewidth=.6,zorder=3);ax.axvline(0,color='#888888',lw=.9);ax.grid(axis='x',lw=.5,color='#e0e0df');ax.set_title('(b) Unmanaged forest, 2020–2050',loc='left');ax.set_xlabel('Net change (percentage points)')
for a in axs:
 for k0 in [1.5,6.5,11.5]:a.axhline(k0,color='#d5d5d3',lw=.7)
fg.subplots_adjust(left=.16,right=.97,wspace=.20,top=.92,bottom=.20)
save(fg,'Fig8_cooking_and_unmanaged_forest')
# Supplements: clear, narrow crop/forest diagnostic only the 3 positive regions;
# show all five (zero labels if zero), record other 14 explicitly.
pp=[r for r in m if r['start']=='2020' and r['end']=='2050'];mp={(r['subregion'],int(r['scenario'])):r for r in pp}
hot=[n for n in names if any(num(mp[n,i]['forest_to_crop_event_ha'])>0 for i in range(1,6))]
fg,axs=plt.subplots(1,len(hot),figsize=(8.8,3.6),sharey=True)
for ax,n in zip(axs,hot):
 f=np.array([num(mp[n,i]['forest_to_crop_event_ha']) for i in range(1,6)])/1000;hh=np.array([num(mp[n,i]['concealed_forest_conversion_lower_bound_event_ha']) for i in range(1,6)])/1000
 ax.bar(np.arange(5),hh,color='#266b50',label='Excess over net expansion (H)');ax.bar(np.arange(5),f-hh,bottom=hh,color='#a2c6ad',label='Remaining events');ax.set_title(n);ax.set_xticks(np.arange(5),[str(i) for i in range(1,6)]);ax.set_xlabel('SSP');ax.grid(axis='y',color='#dfdfdc',lw=.5);ax.set_axisbelow(True)
 for j,x0 in enumerate(f):ax.text(j,x0+.04,f'{x0:.2f}',ha='center',fontsize=7.1)
axs[0].set_ylim(0,2.7);axs[0].set_ylabel('Thousand ha of events');fg.legend(handles=[Patch(fc='#266b50',label='Excess over net expansion (H)'),Patch(fc='#a2c6ad',label='Remaining events')],loc='lower center',ncol=2,frameon=False,bbox_to_anchor=(.5,.035),fontsize=8);fg.text(.5,.005,'Other 14 sub-regions have no mapped forest-to-cropland event in any scenario.',ha='center',fontsize=8)
fg.subplots_adjust(bottom=.30,wspace=.20,top=.90,left=.08,right=.99)
save(fg,'FigS2_regional_forest_conversion')
# Water overlay by definition, simple dot plot; label actual quantity, not wetland loss.
w=rows('wetland_reference_overlap.csv')
fg,ax=plt.subplots(figsize=(7.1,3.25))
for i,tag in enumerate(['dominant','majority']):
 r=[next(r for r in w if r['scenario']==str(s) and r['subregion']=='Uganda' and r['start']=='2020' and r['end']=='2050' and r['wetland_reference']==tag)for s in range(1,6)]
 v=np.array([num(x['unique_crop_gain_wetland_overlap_ha']) for x in r]);ax.barh(y+(i-.5)*.28,v,height=.26,color=['#4b8c93','#b2ccd0'][i],label=['Dominant wetland reference','Aquatic-majority reference'][i])
 for j,vv in enumerate(v):ax.text(vv+20,j+(i-.5)*.28,f'{vv:,.0f}',va='center',fontsize=7.8)
ax.set_yticks(y,short);ax.invert_yaxis();ax.set_xlim(0,2400);ax.set_xlabel('Unique crop-gain footprint overlap (ha)');ax.legend(loc='lower center',bbox_to_anchor=(.5,-.39),ncol=2,frameon=False,fontsize=8);fg.subplots_adjust(bottom=.29,left=.12,right=.99)
save(fg,'FigS3_wetland_overlap')
# Cross-model broad class direction comparison, using own model baseline.
cross=rows('paired_model_common_support.csv',R/'audit')
fg,ax=plt.subplots(1,2,figsize=(8.8,3.6),sharey=True)
for a,klass,code0 in zip(ax,['Cropland','Forest'],[22,None]):
 vals=[];zs=[]
 for s in range(1,6):
  for mod,store in [('Woodman',vals),('Zhang',zs)]:
   rr=next(r for r in cross if r['subregion']=='Uganda' and r['scenario']==str(s) and r['end']=='2050' and r['broad_class']==klass and r['model']==mod);store.append(num(rr['pct_change_from_own_2020']))
 a.axvline(0,lw=.8,c='#555');a.barh(y-.15,vals,height=.28,color='#39768a',label='Woodman country-f');a.barh(y+.15,zs,height=.28,color='#db9a59',label='Zhang')
 a.set_yticks(y,['SSP1','SSP2','SSP3','SSP4*','SSP5']);a.grid(axis='x',lw=.5,c='#e1e1df');a.set_axisbelow(True);a.set_title(klass);a.set_xlabel('Change from own 2020 stock (%)')
ax[0].invert_yaxis();fg.legend(handles=[Patch(fc='#39768a',label='Woodman country-f'),Patch(fc='#db9a59',label='Zhang')],loc='lower center',ncol=2,frameon=False,bbox_to_anchor=(.5,.065))
fg.text(.5,.01,'* SSP4 forcing differs. Common terrestrial support; models use different class definitions and baselines.',ha='center',fontsize=8.2)
fg.subplots_adjust(left=.12,right=.98,bottom=.33,wspace=.18,top=.9)
save(fg,'FigS4_model_class_contrast')
