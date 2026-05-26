# PREVAIL Aim 1 — Infant Gut Resistome Analysis

Analysis code accompanying the PREVAIL (Pregnancy & Early-life Environmental Variability & Infant Lifecourse) cohort studies of the six-week infant gut resistome.

**Paper 1.** Bakare A, et al. *Neighborhood deprivation, delivery mode, and breastfeeding shape the infant gut resistome at six weeks: a prospective metagenomic study (PREVAIL).* [Journal TBD], 2026.

**Paper 2.** Bakare A, et al. *Plasmid-mediated co-resistance signature accompanies* Klebsiella oxytoca *species complex carriage in the six-week infant gut metagenome.* [Journal TBD], 2026.

Corresponding author: Akeem Bakare, University of Cincinnati. bakaream@mail.uc.edu

---

## Overview

This repository contains R code used to generate all results, tables, and figures for the PREVAIL Aim 1 papers on the six-week infant gut resistome (n = 211 mother–infant dyads). Analyses cover ARG richness modeling, differential abundance (ANCOM-BC2), beta-diversity (PERMANOVA), causal mediation, propensity weighting, *bla*OXY co-resistance discovery, and six pre-specified sensitivity analyses (permutation null, MEGARes class enrichment, anchor-specificity control, E-value, mobilome composition, and literature replication).

## Data availability

- **Raw sequencing reads**: NCBI Sequence Read Archive, BioProject [PRJNA927010](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA927010).
- **De-identified count tables and metadata**: provided as Supplementary Data with each manuscript.
- **Individual-level protected health information**: not publicly available due to participant privacy protections under University of Cincinnati IRB protocol [#####]; de-identified data available from the corresponding author on reasonable request and execution of a data use agreement.
- **mobileOG per-sample counts** (Paper 2 input): committed in `data/mobileOG/` once de-identification is verified.

Because the analytic input (`prevail_master.csv`) contains date-of-collection and census-tract fields, it is not committed here. The `00_rehydrate.R` script expects this file at a user-specified local path.

## Repository layout

```
PREVAIL-AIM1-Resistome/
├── README.md
├── LICENSE                                  (MIT)
├── .gitignore
├── R/
│   ├── 00_rehydrate.R                       Rehydration script (run after any R restart)
│   ├── 09_permutation_null.R                Sensitivity S6/T6: permutation null
│   ├── 10_class_enrichment.R                Sensitivity S7/T7: MEGARes class enrichment
│   ├── 11_specificity_control.R             Sensitivity S8/T8: tetQ anchor control
│   ├── 12_evalue_sensitivity.R              Sensitivity S9/T9: E-value
│   ├── 13_mobilome.R                        Mobilome S10-S12/T10-T11: plasmid composition
│   └── 14_literature_overlap.R              Literature S13/T12: Liu 2025 / Pärnänen 2018
├── data/
│   ├── megares_mappings.csv                 MEGARes v3.00 hierarchy lookup (auto-downloaded)
│   └── mobileOG/                            Per-sample mobileOG counts (committed)
├── outputs/                                 CSV results from each script
└── figures/                                 PNG/PDF supplementary figures
```

Paper 1 scripts (`02_arg_richness_ols.R` through `08_iptw_aipw.R`, plus figure-rendering scripts under `R/figures/`) will be added to this repository in a subsequent release.

## Computing environment

Analyses were performed in R 4.3.2 on Windows 11. Key packages used by the scripts in this release:

| Package | Purpose |
|---|---|
| `ggplot2`, `dplyr`, `tidyr`, `readr` | Data manipulation and plotting (all scripts) |
| `EValue` | VanderWeele E-value sensitivity (`12_evalue_sensitivity.R`) |

Paper 1 scripts additionally use: `ANCOMBC` 2.4, `vegan` 2.6, `sandwich` 3.0, `lmtest` 0.9, `mediation` 4.5, `WeightIt` 0.14, `cobalt` 4.5, `MASS` 7.3, `quantreg` 5.97, `patchwork` 1.2.

Bioinformatic preprocessing (Kraken2/Bracken, MetaPhlAn4, MGS2AMR, MEGARes v3.00 alignment, mobileOG-db v1.6) is described in each manuscript's Methods section.

## Reproducing the analyses

After cloning this repository and obtaining `prevail_master.csv` and `prevail_aim1_progress.RData` through the data use agreement process:

1. Edit the `THESIS_DIR` variable at the top of `R/00_rehydrate.R` to point to the directory containing those two input files.
2. From a fresh R session, run `source("R/00_rehydrate.R")`. The script ends with a `stopifnot()` check that the 211/95/116 sample counts match — if it errors, the inputs have drifted.
3. Run each downstream script in order (`R/09_*.R` through `R/14_*.R`). Each is self-contained given the rehydrated session and writes its outputs to `outputs/` and figures to `figures/`.

`09_permutation_null.R` takes ~15–25 minutes (1000 permutations × 389-gene screen × Fisher's exact). All other scripts run in under one minute.

## Citation

If you use this code, please cite the corresponding manuscript and this repository's Zenodo DOI (added upon publication).

## License

Released under the MIT License. See `LICENSE`.
