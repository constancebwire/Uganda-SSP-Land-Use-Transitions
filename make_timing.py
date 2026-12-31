"""Annual profile and concentration diagnostic for Figure S7."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import csv,numpy as np
R=Path(__file__).resolve().parent
plt.rcParams.update({'svg.fonttype':'none','ps.fonttype':42,'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold'})
rows=list(csv.DictReader(open(R/'review/annual_diagnostics.csv')))
fig,axes=plt.subplots(1,2,figsize=(8,3.55),gridspec_kw={'width_ratios':[1.1,1]})
ax=axes[0]
q=[float(r['forest_crop'])/1000 for r in rows if r['subregion']=='Uganda' and r['scenario']=='0']
ax.bar(range(2011,2021),q,color=['#ad5929']*2+['#1b7075']*8)
ax.set_xticks(range(2011,2021,2));ax.set_xlabel('Interval ending year')
ax.set_ylabel('Thousand ha of events');ax.set_title('(a) Uganda, forest to cropland',loc='left')
ax.text(.97,.91,'First two intervals\naccount for %.1f%%'%(100*sum(q[:2])/sum(q)),ha='right',va='top',transform=ax.transAxes)
ax=axes[1];r=[r for r in csv.DictReader(open(R/'review/regional_checks.csv')) if r['subregion']=='Sebei' and r['scenario']!='1']
p=[float(t['loss_peak_share'])*100 for t in r];labs=['SSP'+t['scenario']+'   '+str(t['loss_peak_year']) for t in r]
ax.barh(range(4),p,color='#1b7075');ax.barh(range(4),100-np.array(p),left=p,color='#ad5929')
ax.set_yticks(range(4),labs);ax.invert_yaxis();ax.set_xlim(0,100);ax.set_xlabel('Share in peak interval (%)');ax.set_title('(b) Sebei, cropland loss',loc='left')
for i,v in enumerate(p):ax.text(v-3,i,f'{v:.1f}%',va='center',ha='right',color='white',weight='bold')
for ax in axes:ax.set_axisbelow(True)
fig.subplots_adjust(left=.085,right=.97,wspace=.50,top=.88,bottom=.18)
for ext,folder in [('svg','editable_figures'),('eps','vector_charts'),('png','revised_figures'),('tif','revised_figures')]:
 fig.savefig(R/folder/('FigS7_timing.'+ext),dpi=200 if ext=='png' else 600,bbox_inches='tight',**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tif' else {}))
