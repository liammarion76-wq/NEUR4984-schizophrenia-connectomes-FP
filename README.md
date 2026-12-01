# Structural vs functional connectivity alterations in schizophrenia
NEUR 4984 final project: Liam Marion, Nithya Ramani,  Bonnie Mchone

**Question:** Do structural connectivity (SC) alterations in schizophrenia
co-localize with functional connectivity (FC) alterations?

## Data (not in this repo, too large)
Download from Zenodo (Vohryzek et al., 2020, CC BY 4.0):
https://zenodo.org/records/3758534
Put `27_SCHZ_CTRL_dataset.mat` in `data/`.

Atlas files: from https://github.com/jvohryzek/bert4lausanne2008, put
`lh.sphere`, `rh.sphere`, `lh.inflated`, `rh.inflated`,
`lh.myaparc_125.annot`, `rh.myaparc_125.annot` in `data/bert4lausanne2008/`.

## Dependencies
- MATLAB R2022a+ 
- Statistics and Machine Learning Toolbox
- Brain Connectivity Toolbox (2019_03_03 release)
- FreeSurfer MATLAB readers `read_surf.m`, `read_annotation.m`, `fread3.m`
  (from the `matlab/` folder of https://github.com/freesurfer/freesurfer),
  put in `functions/freesurfer_matlab/`

## Running
Open `scripts/main.m` and change `` and the BCT path at the top
to your own folders, then run section by section.

## Status
- 0. sphere centroids for 219 cortical regions (Lausanne scale 3)
- 1. load/preprocess SC and FC, Table 1 demographics
- 2. consensus Louvain partitions (control-average SC and FC)
- 3. nodal strength, efficiency, participation
- 4. age-adjusted regional effect-size maps (Fig 1)
- 5. spin test of SC vs FC effect maps (Fig 2): no significant
  correspondence (all |r| < 0.08, p_spin > 0.39)
- each file in scripts folder is named accordingly, and should be run in the order presented here
- numbers are also on the top of each file 
