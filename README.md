# Ageing and the long-term trajectory of ventricular volume after spaceflight

Code for statistical analysis in:

> Giraldo DL, *et al.* Ageing and the long-term trajectory of ventricular volume after spaceflight: a longitudinal cohort study in cosmonauts. *The Lancet Medical Imaging & Theranostics* (In press)

## What is in this repository?

R scripts for the three analyses in the paper:

| Analysis | Script |
|---|---|
| Effect of spaceflight beyond normal ageing: age-by-group interaction, cosmonauts vs controls | `R_scripts/01_ageing_lmm.R` |
| Cumulative effect of spaceflight experience: number of previous ISS missions and cumulative years on the ISS | `R_scripts/02_experience_lmm.R` |
| Long-term persistence: pre-flight vs short-term and long-term follow-up | `R_scripts/03_longFU_lmm.R` |

Helper functions for reading data, getting estimates, and plotting `R_scripts/functions/`

Generation of toy data to run the scripts `R_scripts/00_simulate_toy_data.R`

## What is not in this repository?

**Participant data.** MRI data and derived volumes and covariates are not publicly shared. See data sharing statement in the paper.

Instead, there is a script to simulate toy data with the same structure as the study data (`data/`). These data has the sole purpose of showing how the code runs, so they do not reproduce the published results.

**Image processing tools.** Volumes were obtained with three parallel segmentation pipelines:
- CAT12 longitudinal pipeline (CAT12.9, r2665): https://neuro-jena.github.io/enigma-cat12/#standalone
- Non-local means denoising, N4 bias-field correction, and [SynthSeg](https://surfer.nmr.mgh.harvard.edu/fswiki/SynthSeg).
- FastSurfer longitudinal pipeline: https://github.com/Deep-MI/FastSurfer/blob/stable/long_fastsurfer.sh

## How to run it?

Install the required R packages:

```r
install.packages(c("dplyr", "ggplot2", "lme4", "lmerTest", "emmeans",
                   "effectsize", "performance", "ggeffects", "svglite"))
```

From the repository root, generate the toy data and run the analyses:

```bash
Rscript R_scripts/00_simulate_toy_data.R

Rscript R_scripts/01_ageing_lmm.R 
Rscript R_scripts/02_experience_lmm.R 
Rscript R_scripts/03_longFU_lmm.R 
```

Results tables are saved in `results/` and figures in `figures/`.

## Citation

If you use this code, please cite the paper.

## Contact

Diana L. Giraldo Franco [@diagiraldo](https://github.com/diagiraldo)

## Use of AI-assistance

The analysis scripts were written by the author. Claude Opus 5.5 (Anthropic), was used to assist in the preparation of this repository for public release: replacing code that read non-shareable data and writing the toy data generator. The author reviewed all code and text.