# Cell-type composition and the frontal cortex transcriptome of sporadic Creutzfeldt-Jakob disease

Reproducible public-data analysis code for the manuscript "Beyond neuronal loss: what remains of the transcriptomic signature of sporadic Creutzfeldt-Jakob disease after accounting for cell-type composition", submitted to *Molecular Neurobiology*. The repository contains the analysis code only; the manuscript and the submission files are not versioned here.

## Repository structure

- `analysis.R`: the single script that downloads the public data, runs every analysis and writes every number, supplementary table and figure.
- `renv.lock`: exact versions of the R packages used in the reference run (R 4.6.2, Bioconductor 3.23).
- `reference/key_numbers.csv`: key numbers of the reference run, which are the numbers reported in the manuscript; every run is compared against them.
- `data/`: public inputs downloaded from GEO on the first run; only its README is versioned.
- `results/`: regenerated numerical outputs and supplementary tables; only its README is versioned.
- `figures/`: regenerated figures; only its README is versioned.
- `README_reproducibility.md`: requirements, running time, built-in checks, inputs, and the mapping of outputs to the manuscript.

## Quick start

1. Install R 4.6 (any 4.6.x release).
2. Download or clone this repository and keep `analysis.R`, `renv.lock` and `reference/` together.
3. Start a fresh R session, without a restored workspace, and run from the repository folder:

```sh
Rscript analysis.R
```

or, in R or RStudio, `source("analysis.R")`.

The first run installs the package versions recorded in `renv.lock` into a library private to this folder and downloads the public data, so it needs internet access and about 6 GB of free disk space. The run ends by comparing its key numbers with `reference/key_numbers.csv` and stops with a list of differences if any number changed.

## Analysis scope

- Discovery: frontal cortex microarray (GSE124571; 10 sCJD, 10 controls) and RNA sequencing (GSE214373; 5 sCJD, 9 controls), combined by weighted Stouffer meta-analysis into a reproducible signature.
- Robustness: 300 label permutations, outlying samples, leave-one-out, effect-size meta-analysis (Hedges' g), and sex and age adjustment, with age taken from the GSE214374 sample manifest.
- Replication: NanoString neuroinflammation panel in the frontal cortex and cerebellum (GSE160208), with a label-permutation test.
- Cell-type composition: BRETIGEA marker scores and dtangle deconvolution against the GSE67835 and GSE97930 references, the composition-adjusted re-analysis, and its sensitivity analyses (effect attenuation, collinearity, circularity, false discovery rate, leave-one-out and pathway enrichment after adjustment).
- Disease comparison: Alzheimer's and Huntington's disease prefrontal cortex (GSE33000), before and after composition adjustment.

## Interpretation boundary

Composition-adjusted results estimate the difference between patients and controls at the same estimated cell-type composition. They are not cell-intrinsic or causal effects, and because neuronal loss and gliosis are part of the disease, adjustment can remove genuine disease effects as well as confounding. Cohorts are combined at the level of per-gene test statistics and effect sizes, not by merging expression matrices. Candidate genes are hypothesis-generating and have not been validated experimentally.

## Citation

If you use this code, please cite the article (reference to be added on publication) and the archived code described in `CITATION.cff`.

## License

This project is released under the MIT License (see `LICENSE`).
