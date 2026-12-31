"""Recover non-deposited source inputs from the published original files.
Run from archive root after reviewing the data providers' terms.
If source is inaccessible, provide the exact archived input as permitted.
"""
from pathlib import Path
import urllib.request, json, csv, hashlib, subprocess, sys
R=Path(__file__).resolve().parent
I=R/'inputs';S=R/'sources';Q=R/'qa'
for d in (I,S,Q):d.mkdir(exist_ok=True)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
 return h.hexdigest()
def download(url,p):
 tmp=p.with_suffix(p.suffix+'.part')
 with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=120) as r,tmp.open('wb') as f:
  for b in iter(lambda:r.read(1024*1024),b''):f.write(b)
 tmp.replace(p)
manifest={x['path']:x['sha256'] for x in csv.DictReader(open(R/'SOURCE_FILES_EXPECTED.csv'))}
path='sources/UBOS_2024_subregions_response.json';p=R/path
if not p.exists():
 download('https://statistics.ubos.org/nphc/api/get_geospatial_data.php?level=subregion&indicator=population_total',p)
# The official dashboard may evolve; do not silently substitute a new boundary version.
if sha(p)!=manifest[path]:
 raise RuntimeError('UBOS dashboard response differs from the archived source checksum. Recover the exact version from the author (subject to applicable terms).')
if not (I/'UBOS_2024_subregions.gpkg').exists():
 subprocess.run([sys.executable,str(R/'build_boundaries_and_context.py')],check=True)
from review.geometry_signature import signature
if signature(I/'UBOS_2024_subregions.gpkg')!='bd706df950fca1e983eb955c3ad63ea85ca0c766055062e3aab74569e53b771b':
 raise RuntimeError('Boundary contents differ from the verified snapshot.')
meta={x['name']:x for x in json.load(open(S/'Zhang_Figshare_Metadata.json'))['files']}
raw=R/'downloaded_original_Zhang';raw.mkdir(exist_ok=True)
expected=['history_2020.tif']+[f'ssp{s}_{forcing}_{y}.tif' for s,forcing in ((1,'26'),(2,'45'),(3,'70'),(4,'34'),(5,'85')) for y in (2030,2050,2100)]
for n in expected:
 dst=I/('Zhang_'+n)
 if dst.exists():
  if sha(dst)!=manifest['inputs/'+dst.name]:raise RuntimeError('Existing crop checksum mismatch: '+dst.name)
  continue
 f=raw/n
 if not f.exists():
  print('Download',n,flush=True)
  download(meta[n]['download_url'],f)
 subprocess.run([sys.executable,str(R/'crop_zhang.py'),str(f)],check=True)
 if sha(dst)!=manifest['inputs/'+dst.name]:
  raise RuntimeError('Regional output byte hash differs; examine GDAL version, band values and transform before use.')
print('Missing-source acquisition complete.')
