# Figures and analyses

Use the figure links to view the publication data panels. The source links identify the parts of the Python pipeline that generate the observations or perform the inference. The [source table](../docs/figure_sources.csv) lists the generated inputs for individual panels.

| Figure | Scientific question | Source |
|---|---|---|
| [1 · Tissue diversity](figure1_data.pdf) | How much do developmental patterns vary within a seeded F2 population? | [Population simulator](../simulator/simulate_population.py) · [Benchmark](../workflows/benchmark.py) |
| 2 · Assay classes | What aspects of the simulated system can each assay measure? | [Measurement definitions](../definitions/measurement_definitions.csv). The illustration is author artwork. |
| [3 · Measurement distributions](figure3_distributions.pdf) | What variation do the 50 assays capture in the same individuals? | [Benchmark observations](../workflows/benchmark.py) |
| [4 · Benchmark mapping](figure4_mapping.pdf) | Which measurements detect each causal locus after joint calibration? | [Genome scan](../workflows/benchmark.py) · [Calibration family](../workflows/benchmark_calibration.py) |
| [5 · Replicate variability](figure5_replicates.pdf) | How does sample size affect mapping evidence and locus recovery? | [Benchmark](../workflows/benchmark.py) · [Developmental cohort](../scripts/development_cohort.py) |
| [6 · Development](figure6_development.pdf) | How does recovery change across repeated ages and nested sample sizes? | [Observers](../pipeline/observations.py) · [Population scans](../pipeline/run.py) |
| [7 · Complementarity](figure7_complementarity.pdf) | How do panel size and joint measurement affect recovery? | [Random panels](../workflows/panels.py) · [Dv confirmation and paired intervention](../workflows/dv.py) · [Caption](figure_7_caption.txt) |
| [8 · Spatial resolution](figure_8.pdf) | How does spatial averaging affect single-measurement mapping and 14-feature parameter prediction? | [Coarse acquisition and mapping](../workflows/coarse.py) · [Held-out prediction](../workflows/parameter_prediction.py) · [Caption](figure_8_caption.txt) |

The [summary script](../scripts/reproduce.py) builds the manuscript tables. The [plotting script](../scripts/figures.py) renders Figures 1 and 3–8 from regenerated inputs. The reaction schematic in Figure 1 is also author artwork. [Setup and reproduction](../docs/SETUP.md)
