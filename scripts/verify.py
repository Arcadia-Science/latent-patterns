"""Verify collection integrity; never repairs or overwrites a mismatching file."""
from pathlib import Path
import csv,hashlib,sys
R=Path(__file__).resolve().parents[1]
manifest=R/'provenance/repository_manifest.csv'
if not manifest.exists():manifest=R/'provenance/collection_manifest.csv'
with manifest.open() as f:rows=list(csv.DictReader(f))
errors=[]
for row in rows:
 p=R/row['path']
 if not p.is_file():errors.append(f"Missing: {row['path']}");continue
 with p.open('rb') as f:digest=hashlib.file_digest(f,'sha256').hexdigest()
 if digest!=row['sha256']:errors.append(f"Changed: {row['path']}")
if errors:
 print('\n'.join(errors));sys.exit(1)
print(f'Verified {len(rows)} files against {manifest.name}.')
