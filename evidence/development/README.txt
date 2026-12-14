50-measurement panel size across development and population size

Start with status.html while running, report.html when complete, and RESULTS.txt for the numerical summary.
Protocol frozen in PROTOCOL.txt before mapping. This extends the C2 endpoint validation cohort; it does not create new independent validation populations.

Core reusable files
- populations/measurements_XX.npz: measurements[1000,25,50], genotypes[1000,1000], parameters[1000,6], times, names, seed, nested subsample_order.
- populations/mapping_XX_nNNN.npz: causal_adjusted_p[25,50,6], causal_lod[25,50,6], genome_lod[1000,25,50], permutation_maxima[999], selected_indices, availability, OLS check.
- recovery_arrays.npz: detected and adjusted_p[sample_size,population,age,measurement,locus]. Sample sizes100/250/500/1000; ages0..120 by5; loci a,b,Du,Dv,k,mu.
- minimum_panels_annotated.csv: exact empirical optimum for each age/interval, n and target16/18/19/20 populations; original1-based measurement IDs and descriptive names.
- fixed_panel_curves.csv: age-specific success of selected fixed panels.
- detection_long.csv: all scalar causal-marker detection decisions in queryable long format.
- optimizer_validation.json: exact optimization checked against exhaustive smaller subsets on a synthetic software-test dataset; not scientific evidence.
- code/query.py: small functions for loading data, evaluating arbitrary specified panels and querying minima.

Run from the project root with the existing NumPy/Matplotlib environment:
python code/run.py measure
python code/run.py map
python code/summarize.py
python code/report.py
Use actual paths outputs/panel-size-development-50/code/... . The optimizer uses the installed R lpSolve package. Plotting uses local Arcadia PyColor and Suisse fonts. Mapping and measurement stages can run concurrently; mapping waits for each completed measurement checkpoint. All four sizes use the same population and nested organisms. Jobs are restartable from completed files.

Reliability is an observed proportion of20 populations after retrospective selection, not a calibrated prospective probability. Original ideal50 includes built-in noisy and coarse legacy measurements. This analysis fixes the original architecture and a full genome×trait×age calibration family. No correction over sample-size comparisons is claimed. Laboratory acquisition count/cost is distinct from scalar measurement count.
