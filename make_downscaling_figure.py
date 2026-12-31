"""Render the agreement and disagreement between country-f and global-f forest-to-cropland footprints."""
from pathlib import Path
import csv,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'svg.fonttype':'none','ps.fonttype':42})
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.patches import Patch
from osgeo import gdal,ogr
R=Path(__file__).resolve().parent;A=R/'audit';I=R/'inputs';D=R/'analysis';F=R/'revised_figures'
for folder in ['vector_charts','editable_figures']:(R/folder).mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold'})
ds=ogr.Open(str(I/'UBOS_2024_subregions.gpkg'));ly=ds.GetLayerByName('subregions_analysis')
units=[(x['subregion'],x.GetGeometryRef().Clone()) for x in ly]
def polys(g):
 if g.GetGeometryName()=='POLYGON':yield g
 else:
  for i in range(g.GetGeometryCount()):yield from polys(g.GetGeometryRef(i))
def border(ax):
 for n,g in units:
  for p in polys(g):
   a=np.array(p.GetGeometryRef(0).GetPoints());ax.plot(a[:,0],a[:,1],color='#9a9d9a',lw=.6)
base=gdal.Open(str(D/'woodman_historical_2020.tif'));hist=base.ReadAsArray();land=np.isin(hist,[11,22,33,441,442,55,66]);gt=base.GetGeoTransform();nx,ny=base.RasterXSize,base.RasterYSize;ext=(gt[0],gt[0]+nx*gt[1],gt[3]+ny*gt[5],gt[3])
def footprint(path):
 x=gdal.Open(str(path)).ReadAsArray()[10:41];return np.any(np.isin(x[:-1],[441,442])&(x[1:]==22),axis=0)&land
rr=list(csv.DictReader(open(A/'global_f_transition_sensitivity.csv')));oo=list(csv.DictReader(open(A/'global_f_footprint_overlap.csv')))
fg,axs=plt.subplots(2,3,figsize=(8.5,7.6),gridspec_kw={'height_ratios':[1.65,1]})
scs=[1,2,5]
for ax,s in zip(axs[0],scs):
 c=footprint(next(I.glob(f'Woodman_SSP{s}_*country-f*.tif')));g=footprint(next((A/'global_f_inputs').glob(f'Woodman_SSP{s}_*global-f*.tif')));z=np.zeros_like(hist,dtype=np.uint8);z[land]=1;z[hist==77]=2;z[c&~g]=3;z[g&~c]=4;z[c&g]=5
 d=gdal.GetDriverByName('GTiff').Create(str(D/f'forest_to_crop_parameter_overlap_SSP{s}_2050.tif'),nx,ny,1,gdal.GDT_Byte,options=['COMPRESS=DEFLATE','TILED=YES']);d.SetGeoTransform(gt);d.SetProjection(base.GetProjection());d.GetRasterBand(1).SetNoDataValue(0);d.GetRasterBand(1).WriteArray(z);d=None
 ax.imshow(np.where(z>0,z,np.nan),extent=ext,cmap=ListedColormap(['#f0f0eb','#d3e6ee','#d89045','#9065a8','#236d50']),norm=BoundaryNorm(np.arange(.5,6.5),5),interpolation='nearest')
 border(ax);ax.set_xlim(29.47,30.31);ax.set_ylim(-.55,.54);ax.set_aspect('equal');ax.set_title(f'SSP{s} | 2020–2050')
 ax.set_xticks([29.6,29.9,30.2],['29.6°E','29.9°E','30.2°E'])
 ax.set_yticks([-.4,0,.4],['0.4°S','0°','0.4°N'])
 ax.tick_params(labelsize=7,length=2)
 for sp in ax.spines.values():sp.set_visible(False)
 ax.plot([30.08,30.26],[-.50,-.50],lw=1.6,color='black')
 ax.text(30.17,-.47,'≈20 km',ha='center',fontsize=7)
# Rebuild bottom axis spanning first 2 original axes
gs=axs[1,0].get_subplotspec().get_gridspec();axs[1,0].remove();axs[1,1].remove();ax=fg.add_subplot(gs[1,:2])
x=np.arange(3)
for j,mod in enumerate(['country-f','global-f']):
 vv=[float(next(r['forest_to_crop_event_ha'] for r in rr if r['subregion']=='Uganda' and r['scenario']==str(s) and r['parameterization']==mod and r['end']=='2050'))/1000 for s in scs]
 ax.bar(x+(j-.5)*.30,vv,width=.28,label=mod,color=['#d89045','#9065a8'][j])
 for i,v in enumerate(vv):ax.text(i+(j-.5)*.30,v+.09,f'{v:.2f}',ha='center',fontsize=8)
ax.set_xticks(x,[f'SSP{s}' for s in scs]);ax.set_ylim(0,6);ax.set_ylabel('National event area (thousand ha)');ax.set_title('(a) Similar national event totals',loc='left');ax.grid(axis='y',color='#e0e0df',lw=.6);ax.set_axisbelow(True);ax.legend(loc='upper left',frameon=False,fontsize=8)
ax=axs[1,2];j=[100*float(next(r['jaccard'] for r in oo if r['subregion']=='Uganda' and r['scenario']==str(s) and r['end']=='2050' and r['indicator']=='forestcrop')) for s in scs];ax.bar(x,j,color='#236d50',width=.52)
for i,v in enumerate(j):ax.text(i,v+2,f'{v:.0f}%',ha='center',fontsize=9)
ax.set_xticks(x,[f'SSP{s}' for s in scs]);ax.set_ylim(0,100);ax.set_ylabel('Intersection / union (%)');ax.set_title('(b) Footprint agreement',loc='left');ax.grid(axis='y',color='#e0e0df',lw=.6);ax.set_axisbelow(True)
fg.legend(handles=[Patch(fc='#d89045',label='Country-f only'),Patch(fc='#9065a8',label='Global-f only'),Patch(fc='#236d50',label='Both'),Patch(fc='#f0f0eb',label='Other land'),Patch(fc='#d3e6ee',label='Water')],loc='upper center',bbox_to_anchor=(.5,.455),frameon=False,ncol=5,fontsize=8.2)
fg.text(.5,.015,'SSP3 and SSP4 have no mapped forest-to-crop transition in either configuration (overlap undefined).',ha='center',fontsize=8)
fg.subplots_adjust(left=.085,right=.98,bottom=.12,top=.95,hspace=.52,wspace=.31)
fg.savefig(R/'editable_figures'/'Fig7_downscaling_sensitivity.svg',dpi=600,bbox_inches='tight',pad_inches=.05)
for fmt,dpi in [('tif',600),('png',200)]:
 kwargs={'pil_kwargs':{'compression':'tiff_lzw'}} if fmt=='tif' else {}
 fg.savefig(F/f'Fig7_downscaling_sensitivity.{fmt}',dpi=dpi,bbox_inches='tight',pad_inches=.05,**kwargs)
plt.close(fg)
