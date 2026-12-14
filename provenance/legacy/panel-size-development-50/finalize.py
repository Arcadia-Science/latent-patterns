from pathlib import Path
import time,subprocess,sys,json,datetime
O=Path('outputs/panel-size-development-50');start=time.time()
while True:
 measured=len(list((O/'populations').glob('checks_*.json')));mapped=len(list((O/'populations').glob('mapping_*.npz')))
 state=dict(status='running',measured_populations=measured,total_populations=20,mapped_population_sizes=mapped,total_population_sizes=80,updated=datetime.datetime.now().isoformat())
 (O/'status.json').write_text(json.dumps(state,indent=2))
 (O/'status.html').write_text(f'<!doctype html><meta charset="utf-8"><meta http-equiv="refresh" content="30"><title>50-measurement developmental analysis</title><body style="font:18px system-ui;max-width:900px;margin:60px auto;color:#263c36"><h1>50-measurement panel size across development</h1><p>Running: {measured}/20 populations measured; {mapped}/80 population-size mapping analyses saved.</p><p>n = 100, 250, 500, 1,000; 25 ages; 999 genome × measurement × age permutations per population-size.</p><p>Next: exact minimum-panel optimization and final figures. <a href="report.html">Final report (available when complete)</a>.</p><p>Updated {state["updated"]}</p></body>')
 if mapped==80:
  # Ensure the final compressed archive has finished writing before loading.
  time.sleep(10)
  try:
   subprocess.run([sys.executable,str(O/'code/summarize.py')],check=True)
   subprocess.run([sys.executable,str(O/'code/report.py')],check=True)
   state['status']='complete';(O/'status.json').write_text(json.dumps(state,indent=2));(O/'status.html').write_text('<!doctype html><meta http-equiv="refresh" content="0;url=report.html"><a href="report.html">Completed report</a>');print('COMPLETE',flush=True)
  except Exception as e:
   state['status']='analysis_error';state['error']=str(e);(O/'status.json').write_text(json.dumps(state,indent=2));raise
  break
 time.sleep(30)
