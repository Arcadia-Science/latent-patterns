MEASUREMENT PANEL v1.0.0

The panel contains 50 raw observer definitions: 37 reference observers and 13 new joint-chemistry, dynamics, activity, and pulse-response readouts. Controls, inferred kinetic parameters, and clamped biochemical assays are explicitly outside the panel.

measurement_definitions.csv and .json define the ordered schema; ASSAY_SPECIFICATION.txt defines ideal and limited implementations. code/measurement_benchmark.py preserves the legacy observer implementations. code/panel.py implements the new modalities and comparison panels. Both depend on NumPy and the supplied simulation code. manifest.json records hashes of the definition and implementation files.

Compatibility: legacy identifiers and numerical conventions are retained. In particular, spotted_category means optical pattern presence, never spots versus stripes. Spatial correlation retains the original zero-below-cutoff composite convention. Production expression variables are calibrated model drivers, not transcript counts. Future semantic corrections or assay changes require a new panel version; changing detector seeds does not.

The limited scenario changes only the 13 extensions: it includes spatial coarsening, calibration error, detector noise, and reporter saturation together. It is not an isolated test of noise. Reporter readouts are virtual calibrated activity probes. Pulse dose scales with each organism's mean V. See the full specification before biological interpretation.

Data and independent validation are in the sibling extended-panel-validation directory. No prior dataset or R package was changed by this freeze.
