from pathlib import Path
import sys,json,hashlib,datetime
import pandas as pd
R=Path('outputs/measurement-panel-v1.0.0');sys.path.insert(0,str(R/'code'))
from measurement_benchmark import TRAITS
from panel import NEW_NAMES
rows=[]
for i,r in enumerate(TRAITS):
 d=dict(r);d['order']=i+1;d['provenance']='legacy37';d['version']='1.0.0'
 if d['name']=='spotted_category':d['label']='Patterned / unpatterned (optical threshold; legacy ID)';d['definition']+='; does not classify spots versus stripes'
 if d['name']=='expression_u':d['definition']='Calibrated realized a/0.1, including environmental variation; not a transcript count'
 if d['name']=='expression_v':d['definition']='Calibrated realized b/0.9, including environmental variation; not a transcript count'
 rows.append(d)
cat=pd.read_csv('outputs/extended-measurement-pilot/measurement_catalog.csv').set_index('measurement')
for i,n in enumerate(NEW_NAMES):
 r=cat.loc[n];rows.append(dict(order=i+38,name=n,label=n.replace('_',' '),family=r.family,definition=r.definition,provenance='extension13',version='1.0.0',implementation=r.implementation,limitation=r.limitation))
pd.DataFrame(rows).to_csv(R/'measurement_definitions.csv',index=False)
(R/'measurement_definitions.json').write_text(json.dumps(dict(version='1.0.0',count=50,measurements=rows),indent=2))
# The executable semantics and detailed observation model are part of the freeze.
(R/'ASSAY_SPECIFICATION.txt').write_text(Path('outputs/extended-measurement-pilot/PROTOCOL.txt').read_text().split('Mapping:')[0]+'\nThe 50 are 37 reference traits + 13 raw additions; controls and parameter estimates excluded. Legacy trait definitions are in measurement_definitions.csv.\n')
paths=list(R.glob('*.txt'))+list(R.glob('*.csv'))+list(R.glob('*.json'))+list((R/'code').glob('*.py'))+list((R/'code').glob('*.c'))
manifest={str(p.relative_to(R)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths if p.name!='manifest.json'}
(R/'manifest.json').write_text(json.dumps(dict(version='1.0.0',frozen_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),sha256=manifest),indent=2))
