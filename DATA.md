# Data sources — options and decision

The target paper uses HCP: resting-state BOLD from "over 1000 healthy participants"
(1003 for individualised models), with a diffusion-MRI connectome expressed as fibre
density. We are not using that, and that is deliberate.

## What the model actually needs

| Quantity | Used for | Hard requirement |
|---|---|---|
| Structural connectome C (N x N) | coupling matrix | yes |
| Empirical FC (N x N) | the fit target for G | yes |
| Regional BOLD **time series** | estimating omega_j per region from the narrowband peak frequency | yes |
| Inter-region distances | the >80 mm long-range analysis | nice to have |

The binding constraint is **pairing**: SC, FC and timeseries must come from the same
subjects in the same parcellation. SC from one dataset and FC from another, in different
parcellations, cannot be fitted. This rules out a lot of otherwise attractive sources.

## Options assessed

| Source | SC | FC | BOLD timeseries | Parcellations | Install |
|---|---|---|---|---|---|
| **MICA-MICs** | 50 subjects | 50 subjects | yes (.txt) | 18, incl. Desikan-Killiany, ~70-1000 nodes | manual download (OSF / CONP) |
| **cubnm** `cubnm.datasets` | HCP group-average (706 subj) + 2 individuals | same | 2 subjects x 2 sessions | schaefer-100 only | `pip`, **Linux x86-64 only** |
| **neurolib** `Dataset("hcp")` | HCP-derived, 80 regions, + fibre-length matrix | yes (`.FCs`) | yes (N x t) | 80-region, fixed | `pip`, cross-platform |
| **ENIGMA Toolbox** | HCP group-average | HCP group-average | **no** | DK, Glasser, Schaefer 100-400 | `pip`, cross-platform |

ENIGMA is out for project 6: no timeseries means no omega. It remains useful for
project 5, where only the connectome spectrum is needed.

## Decision: use two datasets, for two different jobs

**Development set — `neurolib`'s `hcp` dataset (or `cubnm` if on Linux).**
One pip install, ~80 nodes, ships SC + fibre lengths + BOLD + FC. Use this to build and
debug projects 4 and 6. Do not debug a Lyapunov solve and a data-loading pipeline at the
same time; get the model provably right on a small known-good connectome first.

**Result set — MICA-MICs, Desikan-Killiany.**
50 subjects with paired SC, FC, parcellated timeseries and geodesic distance matrices,
at a node count a laptop can handle. This is what the reported results run on.

Download **derivatives only**. The full release includes raw NIfTI and is far larger
than needed.

## Why using different data from the paper is a strength

A replication that recovers a result on an **independent** dataset is a stronger claim
than re-running the original pipeline on the original data. Different scanner, different
cohort, different tractography pipeline, different parcellation — if the spectral-gap
result survives all that, it is a property of human connectomes and not of HCP
processing choices.

State this explicitly in the README. The weak move would be to imply the HCP result was
reproduced when MICA-MICs was used.

## The possible null result, planned for in advance

The quantum-like signature may be sensitive to connectome construction: tractography
algorithm, streamline-count normalisation, parcellation granularity, interhemispheric
edge handling. It may not reproduce.

**That is a finding, not a failure**, and it should be reported as one, with the
sensitivity analysis that demonstrates it. Write the analysis so that "the spectral gap
is / is not robust to connectome construction" is an informative outcome either way.
Decide the measurement procedure before looking at the answer.
