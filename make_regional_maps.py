"""Generate Figs. 3 and S9, long-form percentages and a private GIS layer from the published endpoint accounts."""
from pathlib import Path
import csv,math,json
import numpy as np
from osgeo import ogr,gdal
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch,Rectangle
from matplotlib.lines import Line2D
gdal.UseExceptions();ogr.UseExceptions()
R=Path(__file__).resolve().parent
def read(n):return list(csv.DictReader(open(R/'tables'/(n+'.csv'))))
den={r['subregion']:float(r['fixed_2020_terrestrial_km2'])*100 for r in read('subregional_area_QA')}
m={(r['subregion'],int(r['scenario']),int(r['from_code']),int(r['to_code'])):float(r['endpoint_area_ha']) for r in read('endpoint_transition_matrices') if r['start']=='2020' and r['end']=='2050'}
db=ogr.Open(str(R/'inputs'/'UBOS_2024_subregions.gpkg'));ly=db.GetLayerByName('subregions_analysis')
units=[(f['subregion'],f.GetGeometryRef().Clone()) for f in ly]
assert len(units)==17
des=[('a','Grass/shrubland → managed forest','Busoga',[55],441),('b','Pasture/rangeland → managed forest','Ankole',[33],441),('c','Cropland → managed forest','Sebei',[22],441),('d','Grass/shrubland → cropland','Madi',[55],22),('e','Other land → managed forest','Buganda',[11,33,55,66],441)]
sc=['SSP1–2.6','SSP2–4.5','SSP3–7.0','SSP4–6.0','SSP5–8.5']
shares={};recs=[];diff=[]
for k,title,focus,orig,end in des:
 for s in range(1,6):
  total=0
  for n,_ in units:
   area=sum(m[n,s,c,end] for c in orig);total+=area
   val=100*area/den[n];shares[k,s,n]=val
   recs.append(['Fig. 3' if k!='e' else 'Fig. S9',k,title,','.join(map(str,orig)),end,n,s,sc[s-1],2020,2050,area,den[n],val])
  diff.append(abs(total-sum(m['Uganda',s,c,end] for c in orig)))
assert max(diff)<1e-5
with (R/'review/regional_map_values.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow('figure,panel,transition,origin_codes,to_code,subregion,scenario,forcing_pair,start,end,endpoint_ha,fixed_land_ha,pct_land'.split(','));w.writerows(recs)
# An additional standalone private GIS layer. Field names encode row letter, scenario and unit.
gp=R/'analysis'/'regional_transitions_2050.gpkg'
if gp.exists():gp.unlink()
ds=ogr.GetDriverByName('GPKG').CreateDataSource(str(gp))
ll=ds.CreateLayer('regional_transitions_2050',ly.GetSpatialRef(),geom_type=ogr.wkbMultiPolygon)
ll.CreateField(ogr.FieldDefn('subregion',ogr.OFTString))
for k,*_ in des:
 for s in range(1,6):ll.CreateField(ogr.FieldDefn(f'{k}_ssp{s}_pct',ogr.OFTReal))
for n,geom in units:
 f=ogr.Feature(ll.GetLayerDefn());f['subregion']=n;f.SetGeometry(ogr.ForceToMultiPolygon(geom.Clone()))
 for k,*_ in des:
  for s in range(1,6):f[f'{k}_ssp{s}_pct']=shares[k,s,n]
 ll.CreateFeature(f)
ll=None;ds=None
ds=ogr.Open(str(gp));ll=ds.GetLayer(0);assert ll.GetFeatureCount()==17
for f in ll:
 for k,*_ in des:
  for s in range(1,6):assert f[f'{k}_ssp{s}_pct']==shares[k,s,f['subregion']]
ink='#152f3b';slate='#3c5961';sea='#c6e4f6';green='#007955';orange='#ad430f'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':ink,'font.size':10,'axes.edgecolor':slate,'xtick.color':slate,'ytick.color':slate,'svg.fonttype':'none'})
def raster(n):
 d=gdal.Open(str(R/'analysis'/n));x,dx,_,y,_,dy=d.GetGeoTransform()
 return d.ReadAsArray(),(x,x+d.RasterXSize*dx,y+d.RasterYSize*dy,y)
c,ext=raster('woodman_endpoint_change_SSP1_2020_2050.tif')
def polys(g):
 if g.GetGeometryName()=='POLYGON':yield g
 else:
  for i in range(g.GetGeometryCount()):yield from polys(g.GetGeometryRef(i))
colors=['#f5f4ec','#d7ecc8','#9cd8ac','#51b79f','#17837e','#164964','#251c44']
labels=['0','>0 to <1','1 to <5','5 to <10','10 to <15','15 to <20','≥20']
def mp(ax,k,s,focus=None):
 for n,g in units:
  v=shares[k,s,n];ix=0 if v==0 else 1+np.searchsorted([1,5,10,15,20],v,side='right')
  for p in polys(g):
   pts=np.array(p.GetGeometryRef(0).GetPoints())
   ax.fill(pts[:,0],pts[:,1],fc=colors[ix],ec='#536762',lw=.28,zorder=1)
   if n==focus:
    for color,lw in [('white',1.8),('#111820',1.0)]:ax.plot(pts[:,0],pts[:,1],lw=lw,c=color,zorder=3)
 ax.imshow(np.where(c==2,1,np.nan),extent=ext,interpolation='nearest',cmap=ListedColormap([sea]),vmin=0,vmax=1,zorder=2)
 ax.set(xlim=(29.45,35.13),ylim=(-1.55,4.32),aspect='equal');ax.axis('off')
 ax.plot([34.01,34.91],[-1.39]*2,lw=.85,color=ink)
def save(f,n):
 for folder,fmt,dpi in [('revised_figures','png',200),('revised_figures','tif',600),('editable_figures','svg',600)]:
  (R/folder).mkdir(exist_ok=True)
  f.savefig(R/folder/(n+'.'+fmt),dpi=dpi,facecolor='white',**({'pil_kwargs':{'compression':'tiff_lzw'}} if fmt=='tif' else {}))
 plt.close(f)
def legend(f,y,sz):
 f.legend(handles=[Patch(fc=col,ec='#668081',lw=.4,label=lab) for col,lab in zip(colors+[sea],labels+['Water'])],loc='center',bbox_to_anchor=(.50,y),frameon=False,ncol=8,handlelength=1.12,handletextpad=.32,columnspacing=1.05,fontsize=sz)
def headers(f,y):
 for i,scn in enumerate(sc):f.text(.11+.195*i,y,scn,ha='center',weight='bold',size=11.2)
fig=plt.figure(figsize=(9.45,10.8))
headers(fig,.967)
for j,(k,title,focus,orig,end) in enumerate(des[:4]):
 top=.945-j*.216
 fig.add_artist(Rectangle((.014,top-.026),.972,.026,transform=fig.transFigure,facecolor='#e9efef',edgecolor='none',zorder=-1))
 fig.text(.025,top-.0185,'('+k+')  '+title,size=11,weight='bold')
 fig.text(.975,top-.0185,focus+' outlined',ha='right',size=10.4,color=slate)
 for i in range(5):
  ax=fig.add_axes([.018+.195*i,top-.188,.184,.157]);mp(ax,k,i+1,focus)
  v=shares[k,i+1,focus];fig.text(.11+.195*i,top-.206,'0%' if v==0 else f'{v:.1f}%',ha='center',size=11,weight='bold')
fig.text(.5,.059,'Share of each subregion’s 2020 land area (%)',ha='center',weight='bold',size=10.7)
legend(fig,.035,10.4)
fig.text(.5,.009,'Values below each map refer to the outlined subregion. Each scale bar represents approximately 100 km.',size=9.7,ha='center',color=slate)
save(fig,'Fig3_regional_transitions')
# S9 combines the original green category across SSPs and shows a geographically fixed detail.
fig=plt.figure(figsize=(9.45,7.8))
fig.text(.018,.956,'(a)  Other land → managed forest, 2020–2050',size=12,weight='bold')
headers(fig,.899)
for i in range(5):
 ax=fig.add_axes([.018+.195*i,.676,.184,.216]);mp(ax,'e',i+1,'Buganda')
 fig.text(.11+.195*i,.648,f"{shares['e',i+1,'Buganda']:.2f}%",size=10.9,weight='bold',ha='center')
fig.text(.5,.606,'Share of 2020 land area (%)  ·  Buganda outlined and reported below each map',size=10.4,ha='center')
legend(fig,.568,10.4)
fig.text(.018,.498,'(b)  SSP1–2.6 north of Lake Victoria',size=11.5,weight='bold')
fig.text(.53,.498,'(c)  Edge of the same patch across pathways',size=11.5,weight='bold')
bx=fig.add_axes([.078,.077,.405,.395])
bx.imshow(np.select([c==0,c==2,c==7],[0,2,3],default=1),extent=ext,interpolation='nearest',cmap=ListedColormap(['white','#f0f1eb',sea,green]),vmin=0,vmax=3)
bx.set(xlim=(31.2,33.4),ylim=(-.38,1.56),aspect='equal')
bx.set_xticks([31.5,32,32.5,33],['31.5°E','32°E','32.5°E','33°E']);bx.set_yticks([0,.5,1,1.5],['0°','0.5°N','1°N','1.5°N'])
bx.tick_params(length=0,pad=4,labelsize=9.4)
for x in bx.get_xticks():bx.axvline(x,color=slate,ls=(0,(4,4)),lw=.83)
for y in bx.get_yticks():bx.axhline(y,color=orange if y==.5 else slate,ls=(0,(4,4)),lw=.96)
bx.annotate('0.5°N',xy=(31.87,.5),xytext=(31.87,.155),ha='center',fontsize=10,color=orange,weight='bold',arrowprops=dict(arrowstyle='-|>',lw=1.25,color=orange))
bx.text(32.78,-.235,'Lake Victoria',color='#385e76',style='italic',ha='center',fontsize=9.3)
fig.text(.53,.435,'Number of green cells per 100-cell row',size=11)
fig.text(.53,.399,'31.5°E to 32.5°E, immediately either side of 0.5°N',size=9.7,color=slate)
for i,t in enumerate(['Pathway','North','South']):fig.text([.53,.81,.94][i],.34,t,ha='right' if i else 'left',size=10.6,weight='bold')
checks=[]
for i in range(5):
 z,_=raster(f'woodman_endpoint_change_SSP{i+1}_2020_2050.tif')
 src=gdal.Open(str(next((R/'inputs').glob(f'Woodman_SSP{i+1}_*country-f*.tif'))))
 a=src.GetRasterBand(11).ReadAsArray();b=src.GetRasterBand(41).ReadAsArray()
 x,dx,_,y,_,dy=src.GetGeoTransform()
 assert abs(x+210*dx-31.5)<2e-6 and abs(x+310*dx-32.5)<2e-6 and abs(y+390*dy-.5)<2e-6
 mask=np.isin(a,[11,33,55,66])&(b==441)
 assert np.array_equal(z==7,(z>0)&mask)
 assert np.isin(a[389:391,210:310],[11,22,33,441,442,55,66]).all()
 counts=mask[389:391,210:310].sum(axis=1).tolist();checks.append(counts)
 for j,t in enumerate([sc[i]]+counts):
  fig.text([.53,.81,.94][j],.282-.054*i,str(t),ha='right' if j else 'left',size=11,color=green if j==1 else ink,weight='bold' if j==1 else 'normal')
fig.text(.53,.018,'Counts describe the grid edge, not an area estimate.',size=9.7,color=slate)
save(fig,'FigS9_grid_effect')
report={'regional_values':len(recs),'max_national_residual_ha':max(diff),'gis_values_reopened':len(recs),'green_cells_one_row_north_south':checks,'green_cells_match_primary_rasters':True}
print(report);(R/'review/regional_map_QC.json').write_text(json.dumps(report,indent=2))
