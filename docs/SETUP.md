# Setup and reproduction

Use Python 3.12 and a C compiler available as `cc`. Start with a fresh checkout.

```sh
git clone https://github.com/Arcadia-Science/latent-patterns.git
cd latent-patterns
conda env create --file envs/dev.yml
conda activate latent-patterns
python scripts/verify.py
```

Alternatively, from the repository root, use a Python virtual environment and the same package lock:

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.lock.txt
python scripts/verify.py
```

## Try one individual

```sh
python scripts/smoke_simulator.py
```

Open `build/simulator_smoke/measurements.csv` for all 50 measurements and `development.png` for four developmental ages. This illustrative run generates one individual's fields using the seeded developmental genotype population. The full experiment calculates acquisition noise across the entire population.

## Reproduce the manuscript

```sh
python scripts/paper_pipeline.py --workers 6
```

Allow at least 10 GB of free working space in addition to the environment. A clean six-worker run on arm64 macOS took 1 hour 42 minutes and used 6.7 GiB for generated study outputs. Runtime varies with hardware. The command generates the benchmark, 20 developmental populations, random panels, Dv experiments and spatial-resolution analyses, then writes and validates 13 tables and renders seven scientific figures. Rerun the same command to resume. Generated data stay under `build/`. The reaction schematic and conceptual assay illustration are author artwork.

After a run, validate or plot independently:

```sh
python scripts/validate.py
python scripts/figures.py
```

Find the tables and numerical comparison report in `build/from_seed/paper/` and plots in its `figures/` directory. The [pipeline guide](full_pipeline.md) lists individual stages. The [reference guide](../reference/README.md) documents the independent numerical baseline and tolerances.

## Test the installation

```sh
python -m unittest discover -s tests
```

## Historical archive

With the historical files mounted under `data/raw/`, `python scripts/paper_pipeline.py --validate-archive` also compares regenerated arrays with those files. To summarize and plot the archive directly, run `python scripts/reproduce.py --archive` followed by `python scripts/figures.py --archive`. Both write under `build/`.
