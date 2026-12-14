"""Query saved data without rerunning development or calibration.

Example:
    from query import load_population, evaluate_panel, minimum_panels
    data = load_population(1, 250)
    result = evaluate_panel([5, 38, 49], n=250, start=20, stop=120)

Measurement IDs are ONE-based frozen-panel IDs. Organism indices are zero-based.
"""
from pathlib import Path
import csv
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
def load_population(population, n=1000):
    z=np.load(ROOT/'populations'/f'measurements_{population:02}.npz')
    ix=z['subsample_order'][:n]
    return dict(measurements=z['measurements'][ix],genotypes=z['genotypes'][ix],parameters=z['parameters'][ix],indices=ix,names=z['names'],times=z['times'])
def evaluate_panel(measurement_ids, n=250, start=0, stop=120):
    ids=np.asarray(measurement_ids,dtype=int)-1
    if not len(ids) or ids.min()<0 or ids.max()>=50:raise ValueError('Use measurement IDs 1..50')
    result=[];times=None
    for p in range(1,21):
        z=np.load(ROOT/'populations'/f'mapping_{p:02}_n{n}.npz')
        times=np.arange(0,121,5);keep=(times>=start)&(times<=stop)
        result.append((z['causal_adjusted_p'][keep][:,ids,:]<=.05).any(axis=1).all(axis=1))
    success=np.stack(result)
    return dict(times=times[keep],age_success_counts=success.sum(axis=0),whole_interval_success_count=int(success.all(axis=1).sum()),population_age_success=success)
def minimum_panels(n=None,target=20):
    with (ROOT/'minimum_panels_annotated.csv').open() as f:rows=list(csv.DictReader(f))
    return [r for r in rows if (n is None or int(r['n'])==n) and int(r['target_populations'])==target]
