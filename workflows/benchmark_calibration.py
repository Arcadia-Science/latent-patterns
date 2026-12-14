"""Select the manuscript assays from a benchmark scan and its shared permutations."""
import numpy as np


def column_indices(source_names, paper_names):
    names = list(source_names)
    return [names.index(key if key in names else 'ideal_' + key) for key in paper_names]


def paper_scan(scan, paper_names):
    ix = column_indices(scan['names'], paper_names)
    variable = scan['variable'][ix]
    # Permutation maxima omit constant columns, unlike the observed LOD matrix.
    compressed = np.cumsum(scan['variable']) - 1
    null = scan['permutation_maxima'][:, compressed[np.asarray(ix)[variable]]]
    return dict(names=np.asarray(paper_names), variable=variable, lod=scan['lod'][:, ix],
                permutation_maxima=null, joint_threshold=np.quantile(null.max(axis=1), .95))
