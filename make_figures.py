"""Render historical and scenario stock maps and the separate Zhang urban endpoint comparison."""
from pathlib import Path
import csv,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'svg.fonttype':'none','ps.fonttype':42})
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.patches import Patch
from osgeo import gdal,ogr
R=Path(__file__).resolve().parent; T=R/'tables'; A=R/'analysis'; F=R/'revised_figures';F.mkdir(exist_ok=True)
for folder in ['vector_charts','editable_figures']:(R/folder).mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'savefig.facecolor':'white'})
sc=['SSP1–2.6','SSP2–4.5','SSP3–7.0','SSP4–6.0','SSP5–8.5']
colors=['#b94b48','#f3d87c','#be9959','#238d83','#123f50','#bfd9ac','#cfbfb0','#9abfd5']
codes=[11,22,33,441,442,55,66,77];labels=['Urban','Cropland','Pasture/rangeland','Managed forest','Unmanaged forest','Grass/shrubland','Sparse / bare','Water']
regcolors={'Central':'#d99d57','Eastern':'#89a86e','Northern':'#8cb6cc','Western':'#b59bc5'}
ds=ogr.Open(str(R/'inputs/UBOS_2024_subregions.gpkg'));ly=ds.GetLayerByName('subregions_analysis')
units=[]
for ft in ly:
 g=ft.GetGeometryRef().Clone()
 units.append((ft['code'],ft['subregion'],ft['region'],g))
units.sort();names=[u[1] for u in units]
def polygons(g):
 if g.GetGeometryName()=='POLYGON':yield g
 else:
  for i in range(g.GetGeometryCount()):yield from polygons(g.GetGeometryRef(i))
def border(ax,fill=False):
 for _,n,r,g in units:
  for p in polygons(g):
   pts=np.array(p.GetGeometryRef(0).GetPoints());ax.fill(pts[:,0],pts[:,1],facecolor=regcolors[r] if fill else 'none',edgecolor='#4e5658',linewidth=.28 if not fill else .55)
def base(ax):
 ax.set_xlim(29.5,35.1);ax.set_ylim(-1.55,4.35);ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([])
 for sp in ax.spines.values():sp.set_visible(False)
def mapr(ax,path):
 d=gdal.Open(str(path));g=d.GetGeoTransform();a=d.ReadAsArray();v=np.full(a.shape,np.nan)
 for i,c in enumerate(codes):v[a==c]=i
 ax.imshow(v,extent=(g[0],g[0]+d.RasterXSize*g[1],g[3]+d.RasterYSize*g[5],g[3]),cmap=ListedColormap(colors),norm=BoundaryNorm(np.arange(-.5,8.5),8),interpolation='nearest');border(ax);base(ax)
def save(fig,n):
 if n.startswith('FigS1_'):fig.savefig(R/'vector_charts'/(n+'.eps'),bbox_inches='tight')
 fig.savefig(R/'editable_figures'/(n+'.svg'),dpi=600,bbox_inches='tight')
 fig.savefig(F/(n+'.tif'),dpi=600,bbox_inches='tight',pil_kwargs={'compression':'tiff_lzw'});fig.savefig(F/(n+'.png'),dpi=180,bbox_inches='tight');plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(8,4.5))
for ax,y in zip(axs,[2010,2020]):mapr(ax,A/f'woodman_historical_{y}.tif');ax.set_title(str(y),fontsize=12,weight='bold')
fig.legend(handles=[Patch(fc=c,label=l) for c,l in zip(colors,labels)],loc='lower center',ncol=4,frameon=False);fig.subplots_adjust(bottom=.14,wspace=.07);save(fig,'FigS5_historical_land_use')
fig,axs=plt.subplots(5,3,figsize=(8,12.3))
for i,s in enumerate(range(1,6)):
 for j,y in enumerate([2030,2050,2100]):
  ax=axs[i,j];mapr(ax,A/f'woodman_SSP{s}_{y}.tif')
  if i==0:ax.set_title(str(y),fontsize=12,weight='bold')
  if j==0:ax.text(-.04,.5,sc[i],transform=ax.transAxes,rotation=90,ha='right',va='center',weight='bold')
fig.legend(handles=[Patch(fc=c,label=l) for c,l in zip(colors,labels)],loc='lower center',ncol=4,frameon=False);fig.subplots_adjust(bottom=.06,top=.96,left=.10,right=.98,hspace=.035,wspace=.025);save(fig,'FigS6_all_SSP_snapshots')
def read(n):return list(csv.DictReader(open(T/n)))
def vals(rows,k):return np.array([float(r[k]) for r in rows])
x=np.arange(5)
z=[r for r in read('Zhang_urban_supplement.csv') if r['subregion']=='Uganda' and r['start']=='2020' and r['wetland_reference']=='dominant']
fig,axs=plt.subplots(1,2,figsize=(8.5,3.6))
for a,key,title in zip(axs,['projected_new_urban_footprint_ha','cropland_to_urban_endpoint_ha'],['(a) New urban footprint','(b) Cropland → urban']):
 for j,y in enumerate([2030,2050,2100]):a.bar(x+(j-1)*.23,vals(sorted([r for r in z if r['end']==str(y)],key=lambda r:r['scenario']),key)/1000,width=.22,label=str(y),color=['#e3cf9b','#cb9b62','#9a5945'][j])
 a.set_xticks(x,['SSP1','SSP2','SSP3','SSP4*','SSP5']);a.set_title(title,loc='left',weight='bold');a.set_ylabel('Thousand ha (endpoint contrast)');a.legend(frameon=False,loc='upper left')
fig.tight_layout();save(fig,'FigS1_urban_endpoint')
