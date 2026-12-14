"""Run the unchanged study with a checked numerical acceleration."""
import json,sys,runpy
import study as S
from fast_mapping import mapping
# Spawned workers execute this module too, so each receives the same mapping kernel.
S.verify()
amendment=json.loads((S.OUT/'execution_amendment.json').read_text())
for p,h in amendment['hashes'].items():assert S.digest(S.OUT/p)==h
S.mapping=mapping
if __name__=='__main__':
 if sys.argv[1]=='validate':S.validate()
 elif sys.argv[1]=='null':runpy.run_path(str(S.OUT/'code/null_audit.py'),run_name='__main__')
 else:raise ValueError('Expected validate or null')
