# Effects of image resolution on the reproducibility of MRI relaxometry data

Gayer et al. (2026)

This repository contains selected MATLAB scripts accompanying the manuscript.

## Scripts

- `preprocessing_github.m` — Spatial preprocessing examples using SPM12 and hMRI, including midpoint averaging, template creation, registration and smoothing.
- `voxelwise_github.m` — Voxelwise scan–rescan log differences, WCV, BCV and ICC(2,1).
- `regional_analysis_github.m` — Regional WCV, BCV and ICC(2,1) calculations in native and midpoint average space at 1 mm and 1.5 mm resolution.

## Requirements

MATLAB, SPM12 and the hMRI toolbox. Local paths and study-specific inputs must be configured. The preprocessing script contains selected workflow examples rather than a complete automated pipeline.

## Data availability

Participant-level MRI data are not included in these scripts. See the manuscript and supplementary materials for further details.
