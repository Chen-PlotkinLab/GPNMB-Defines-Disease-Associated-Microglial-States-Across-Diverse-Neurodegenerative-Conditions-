# GPNMB Defines Disease Associated Microglial States Across Diverse Neurodegenerative Conditions

Code to reproduce the analyses and figures in:

> **GPNMB Defines Disease Associated Microglial States Across Diverse Neurodegenerative Conditions**
> Cooper K. Penner, Marc Carceles-Cordon*, Randy Cai, Masen L. Boucher, Michael D. Gallagher, Adama J. Berndt, Vivianna Van Deerlin, Edward B. Lee, Kelvin Luk,  Alice S. Chen-Plotkin
>
>
> * These authors contributed equally.
>



## Overview

This repository contains the scripts used to generate the figures and run the analyses in the manuscript above. It covers:

- Harmonization of ALS, PD, and AD single-nucleus RNA-seq datasets and consensus co-expression network analysis (hdWGCNA)
- Machine-learning (XGBoost), pseudotime, and differential expression analyses of microglial states
- Statistical analysis of microglial uptake, lipid accumulation, and chemotaxis assays
- Clinical, genetic (rs199347), neuropathological, and Mendelian randomization analyses in human cohorts

Scripts are organized by figure. 

## Repository structure

```
.
├── Figure_1/        # Data harmonization, hdWGCNA, XGBoost, pseudotime, module stability
├── Figure_2/        # Per-disease processing, DEG, GO, and GPNMB+ microglia analyses
├── Figure_3_5/      # Mixed-effects models for uptake (Fig. 3) and lipid (Fig. 5) assays
├── Figure_4/        # Chemotaxis (scratch assay) video analysis
├── Figure_6_7/      # Clinical, genetic, pathology, and Mendelian randomization analyses
└── README.md
```

## Requirements

| Software | Version | Used for |
|---|---|---|
| R | Version 2024.12.0+467 | Single-cell, network, clinical, and statistical analyses |
| MATLAB |2024B | Microscopy and chemotaxis video analysis |

**Before running:** please note that currently scripts use hard-coded input and output paths. Update these to match your local directory layout.


## Figure-to-script guide

Supplementary material is referred to as Extended Data (ED) figures and Supplementary Tables.

### Figure 1 — Cross-disease microglial network analysis

| Script | Output |
|---|---|
| `HDWGCNAMarriage_Updated_WithoutAncillaryPipeline` | Harmonizes the ALS, PD, and AD datasets, then runs hdWGCNA (Fig. 1B, 1C, 1E, 1F) and the XGBoost analyses (ED Fig. 2) |
| `pseudoTimeMarriageScript` | Pseudotime analysis on the joint object (Fig. 1G–I) |
| `BrownModule_TestTrifecta` | Joint module stability tests (ED Fig. 3). Also contains a leave-one-out analysis not reported in the paper |

### Figure 2 — GPNMB+ microglia across diseases

| Script | Output |
|---|---|
| `ALS_Analysis_v1`, `PD_Analysis_v2`, `SEA-AD_Analysis_v2` | Initial processing of each dataset and DEG analyses (ED Fig. 6) |
| `Fig_Lollipop_SharedUp_BP` | GO enrichment and semantic reduction (ED Fig. 6) |
| `goTerm_andVennMaker_Cluster6` | Venn diagrams (Fig. 2D) |
| `Fig_MetaVolcano` | Meta-volcano plot (Fig. 2E) |
| `FigPanelDamModules` | Module heatmap (Fig. 2G) |
| `Fig_GPNMBPos_by_Cluster` | Right panels of ED Fig. 5 |

### Figures 3 and 5 — Uptake and lipid assays

| Script | Output |
|---|---|
| `GLME_ABETA`, `GLME_aSyn`, `GLME_Zymo` | Mixed-effects models for Aβ, α-synuclein, and zymosan uptake (Fig. 3) |
| `GLME_Lipids` | Mixed-effects models for lipid accumulation (Fig. 5) |

### Figure 4 — Chemotaxis

| Script | Role |
|---|---|
| `ScratchTrackMain` | Main pipeline: global and single-cell chemotaxis metrics from scratch-assay videos |
| `ChemotaxisVideoFigureGlean` | Helper called by `ScratchTrackMain` |
| `DrawScratch` | Helper: GUI for manually defining the scratch boundary |
| `scratchMaskMaker` | Helper: initial image binarization |
| `ScratchTrackANalyzeJointAnalysis` | Statistical testing and plotting |

### Figures 6 and 7 — Clinical, genetic, and pathology analyses

**Run order:** run `Make_Figure7_tables.R`, `SEAAD_Clinical_Build.R`, and `AMPPD_Clinical_Build.R` first. `Make_ClinicalFigures` uses their outputs.

| Script | Output |
|---|---|
| `Make_Figure7_tables.R` | Input tables for the clinical figures |
| `SEAAD_Clinical_Build.R` | Builds the SEA-AD clinical/genotype tables |
| `AMPPD_Clinical_Build.R` | Builds the AMP-PD clinical/genotype tables |
| `Make_ClinicalFigures` | Clinical and genetic association panels for Fig. 6 and most of Fig. 7, plus the supplementary SEA-AD pathology-by-genotype panel |
| `Make_Figure7DE` | Heatmap and statistical tests of Aβ plaque burden across the INDD cohort (Fig. 7E |
| `StatisticalTestsonAbetaEnrichment` | Statistical tests on IHC Aβ-enrichment analyses (Fig. 7G) |
| `MendelianRandomizationWorkflow` | Full Mendelian randomization analysis (two-sample and one-sample) and associated figures |
| `MakeSuppTables8_9` | Supplementary Tables 8 and 9 |


### Other analyses

| Script | Output |
|---|---|
| `EveCytokineAnalysisScript1` | Cytokine panel analysis (Eve Technologies) (|

## Code status and maintenance

This repository is an archival record of the code used for the manuscript. It is shared for transparency and reproducibility, not as a maintained software package.

- **Updates.** We will fix errors that affect the reproducibility of the published results. We do not plan to add features or adapt the code for other datasets or software versions.
- **Issues.** Please report bugs or questions by reaching out to the corresponding author We will try to respond but cannot guarantee a timeline.
- **Pull requests.** Because the code is tied to published results, we generally do not merge external pull requests. Please open an issue first.
- **Reuse.** You are welcome to adapt these scripts for your own work under the terms of the license below. Please cite the paper if you do.


## License

[TODO: e.g. MIT License, see `LICENSE`.]

## Contact

- **Code questions:** open a [GitHub Issue](../../issues), or contact Cooper K. Penner (cooper.penner@pennmedicine.upenn.edu)
- **Corresponding author:** Alice S. Chen-Plotkin (alice.chenplotkin@pennmedicine.upenn.edu)

Chen-Plotkin Lab, [https://chenplotkinlab.org/]
