"""Verify every member in the archive manifest."""
from pathlib import Path
import csv,hashlib
R=Path(__file__).resolve().parent
items=list(csv.DictReader(open(R/'PACKAGE_SHA256.csv')))
for row in items:
 p=R/row['path'];assert p.is_file(),p
 assert p.stat().st_size==int(row['size_bytes']),p
 assert hashlib.sha256(p.read_bytes()).hexdigest()==row['sha256'],p
print('Verified',len(items),'archive members.')
