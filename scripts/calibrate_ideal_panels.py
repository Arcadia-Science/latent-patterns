"""Rebuild Figure 7A permutation exceedance counts from archived populations."""
import json
import os
import sys
from pathlib import Path

for key in ('VECLIB_MAXIMUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import numpy as np
from workflows.panels import map_population
from workflows.common import save_npz, write_json


def main():
    cfg = json.loads((ROOT / 'configs/panel_recovery.json').read_text())
    raw = ROOT / 'data/raw/panels'
    orders = np.load(raw / 'orderings.npy')
    out = ROOT / 'build/archive_panel_calibration'
    out.mkdir(parents=True, exist_ok=True)
    for arch in cfg['architectures']:
        for rep in range(cfg['replicates']):
            name = f"{arch['name']}_{rep}"
            with np.load(raw / name / 'population.npz') as data:
                scan, checks = map_population(data, arch, orders, cfg)
            save_npz(out / f'{name}.npz', exceedances=scan['exceedances'], ranks=scan['ranks'])
            write_json(out / f'{name}.json', checks)
            print(f'Calibrated {name}', flush=True)


if __name__ == '__main__':
    main()
