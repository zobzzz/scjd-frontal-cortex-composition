# Reproducibility notes

These notes describe how `analysis.R` reproduces the results of the manuscript "Beyond neuronal loss: what remains of the transcriptomic signature of sporadic Creutzfeldt-Jakob disease after accounting for cell-type composition".

## Reference run

The numbers in the manuscript come from a run with R 4.6.2 on Windows 11 (x64) and the package versions in `renv.lock`, which include limma 3.68.5, DESeq2 1.52.0, GEOquery 2.80.0, BRETIGEA 1.0.3, dtangle 2.0.10, clusterProfiler 4.20.3, fgsea 1.38.0, msigdbr 26.1.1 and org.Hs.eg.db 3.23.1 (Bioconductor 3.23). The complete session information of that run is written to `results/sessionInfo.txt`.

## Requirements

- R 4.6 (any 4.6.x release). The script stops if another minor version of R is used and warns if the patch version differs from the reference run.
- Internet access on the first run, to install packages and download the public data.
- About 6 GB of free disk space.
- On Windows, every package is installed from a pre-built binary, so no compiler is needed. On macOS and Linux, some packages may be built from source, which requires the usual compilers and development libraries.

## What the script does and checks

1. Stops if the R session already contains objects, for example from a restored `.RData`.
2. Installs the package versions recorded in `renv.lock` into a library private to the repository folder (`renv/`), without changing packages installed elsewhere, and stops if any loaded version differs from the lockfile.
3. Downloads the public data from GEO into `data/`, skipping files that are already present, and writes the MD5 checksum of every input file to `results/input_md5.csv`.
4. Runs the analysis and writes `results/` and `figures/`.
5. Compares `results/key_numbers.csv` with `reference/key_numbers.csv` and stops with an error that lists any difference.

## Running time

The 300 label permutations of the discovery analysis take most of the running time, several hours on a laptop. They are saved in `results/permutations.csv` together with a fingerprint of the seed, the number of permutations, the R version, the package versions and the MD5 checksums of the inputs. An interrupted run resumes where it stopped, and the script refuses to reuse the permutations if any part of the fingerprint changed. With the permutations already computed, a complete rerun takes well under an hour. Keep the computer from sleeping during the first run.

## Inputs

| Accession | Files used | Role in the analysis |
|---|---|---|
| GSE124571 | Series matrix and GPL14951 annotation | Discovery, Illumina microarray, frontal cortex (technical replicate GSM3536990 removed) |
| GSE214373 | Series matrix and raw counts | Discovery, RNA sequencing, frontal cortex |
| GSE214374 | Sample manifest only | Age, sex, post-mortem interval and *PRNP* codon 129 genotype of the GSE214373 donors |
| GSE160208 | Series matrix and RCC files | Replication, NanoString neuroinflammation panel, frontal cortex and cerebellum |
| GSE67835 | Series matrix and per-cell counts | Single-cell reference for deconvolution (285 adult cortical cells) |
| GSE97930 | Frontal cortex single-nucleus counts | Single-nucleus reference for deconvolution (10,319 frontal cortex nuclei) |
| GSE33000 | Series matrix and platform annotation | Alzheimer's and Huntington's disease comparison, prefrontal cortex |

The search of GEO, ArrayExpress, the European Nucleotide Archive and OmicsDI was carried out on 10 December 2026; queries and record counts are in Supplementary Table S1.

## Outputs and their place in the manuscript

| Output | Manuscript item |
|---|---|
| `results/key_numbers.csv` | Numbers reported in the main analyses |
| `results/key_numbers_revision.csv` | Numbers of the sensitivity analyses of the composition adjustment |
| `results/Supplementary_Tables.xlsx` | Supplementary Tables S1–S24 |
| `results/Supplementary_Tables_revision.xlsx`, sheets R1–R10 | Supplementary Tables S25–S34 (R1 = S25, …, R10 = S34) |
| `figures/Fig1_study_design.tiff` to `figures/Fig6_disease_overlap.tiff` | Figures 1–6 |
| `figures/FigS1_subtype_score.tiff` to `figures/FigS4_hedges_g_forest.tiff` | Supplementary Figures S1–S4 |

The sheets of the revision workbook map to the supplementary tables as follows: R1 effect attenuation (S25), R2 collinearity (S26), R3 circularity (S27), R4 false discovery rate after adjustment (S28), R5 Hedges' g (S29), R6 genes retained by both methods in Alzheimer's and Huntington's disease (S30), R7 leave-one-out of the adjusted analyses (S31), R8 Hallmark enrichment after adjustment (S32), R9 age and post-mortem interval in GSE214373 (S33) and R10 NanoString label permutation (S34).

Online Resource 1 (ESM_1.xlsx) joins the two workbooks, with the revision sheets renamed S25–S34 and no other change. Online Resource 2 (ESM_2.pdf) contains Supplementary Figures S1–S4. Figures are written as TIFF files at 600 dpi with LZW compression, 174 mm wide (84 mm for Figure S1), with PNG previews.

## Sensitivity to the gene annotation

Gene identifiers are mapped with org.Hs.eg.db, whose Ensembl-to-Entrez mapping changes between releases. In an independent re-analysis with separately written code, R 4.5.1 and two releases of the annotation (3.21.0 and 3.24.6), the counts of differentially expressed genes and the 33 genes retained after marker adjustment were reproduced exactly, the combined signature differed by one or two genes (2,258 and 2,261 instead of 2,259), deconvolution retained 20 and 21 genes instead of 19, and the nine genes retained by both adjustment methods were recovered, with a tenth gene (*NOC4L*) under release 3.21.0. This is why the script installs and checks the versions in `renv.lock`.

## Interpretation boundaries

- Composition-adjusted analyses estimate the difference between patients and controls at the same estimated cell-type composition, not cell-intrinsic or causal effects. Because neuronal loss and gliosis are part of the disease, adjustment can remove genuine disease effects as well as confounding.
- The composition references come from tissue without prion disease and do not capture reactive glial states.
- Cohorts are combined at the level of per-gene test statistics (weighted Stouffer) and standardized effect sizes (Hedges' g), not by merging expression matrices.
- Candidate genes are hypothesis-generating; none has been validated experimentally.
