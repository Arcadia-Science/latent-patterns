"""Regenerate the frozen developmental cohort, one resumable population at a time."""
from pathlib import Path
import argparse,json,subprocess,sys,time
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=6);p.add_argument('--start',type=int,default=1);p.add_argument('--end',type=int,default=20);p.add_argument('--validate-archive',action='store_true');a=p.parse_args()
if not 1<=a.start<=a.end<=20:p.error('population range must lie within 1..20')
base=json.loads((ROOT/'configs/development_population_01.json').read_text());out=ROOT/'build/from_seed';out.mkdir(parents=True,exist_ok=True)
config_dir=out/'configs';config_dir.mkdir(exist_ok=True)
status=out/'cohort_status.json';records=json.loads(status.read_text()) if status.exists() else {}
for rep in range(a.start,a.end+1):
 c=json.loads(json.dumps(base));seed=2027100700+rep;c.update(population=rep,seed=seed)
 c['subsampling']['anchor_seed']=[2027100700,rep,81,250];c['subsampling']['remainder_seed']=[seed,5050];c['mapping']['seed_prefix']=[seed,50100]
 config=config_dir/f'development_population_{rep:02}.json';config.write_text(json.dumps(c,indent=2)+'\n')
 run=out/f'development_{rep:02}';log=out/f'development_{rep:02}.log';start=time.time()
 print(f'START population {rep}/20',flush=True)
 with log.open('a') as f:
  result=subprocess.run([sys.executable,str(ROOT/'scripts/from_seed.py'),'--config',str(config),'--out',str(run),'--workers',str(a.workers),*(['--validate-archive'] if a.validate_archive else [])],stdout=f,stderr=subprocess.STDOUT)
 records[str(rep)]={'exit_code':result.returncode,'seconds':time.time()-start,'log':str(log.relative_to(ROOT)),'completed':result.returncode==0 and (run/'completion.json').exists()}
 tmp=status.with_suffix('.tmp');tmp.write_text(json.dumps(records,indent=2)+'\n');tmp.replace(status)
 if result.returncode:raise RuntimeError(f'Population {rep} failed; inspect {log}')
 print(f'PASS population {rep}/20 ({time.time()-start:.0f}s)',flush=True)
print('Developmental cohort complete.',flush=True)
