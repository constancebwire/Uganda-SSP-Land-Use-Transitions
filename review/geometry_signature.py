"""Fingerprint layer contents independently of GeoPackage timestamps or SQLite storage."""
from osgeo import ogr
from pathlib import Path
import hashlib,json,sys
ogr.UseExceptions()
def signature(p):
 ds=ogr.Open(str(p));h=hashlib.sha256()
 for layer in sorted((ds.GetLayerByIndex(i) for i in range(ds.GetLayerCount())),key=lambda l:l.GetName()):
  h.update(layer.GetName().encode());h.update(str(layer.GetSpatialRef().GetAuthorityCode(None)).encode())
  for f in layer:
   h.update(json.dumps(f.items(),sort_keys=True).encode());h.update(f.GetGeometryRef().ExportToWkb(ogr.wkbNDR))
 return h.hexdigest()
if __name__=='__main__':print(signature(Path(sys.argv[1])))
