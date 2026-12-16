# Diverse_BOLD_Response_to_Sustained_Somatosesnory_Stimulation
Repository holding the code to characterize the BOLD responses to sustained somatosensory stimulation with ultra-high temporal resolution

## Structure:

<b> A_experiment </b> <br>
  - code to run the experiment

<b> B_preprocessing_voxel </b> <br>
  - code to run preprocessing, including reordering function

<b> C_statistics_voxel </b> <br>
  - code to run statistical analysis in voxel space, including permutation tests

<b> D_prepro_and_stats_surface </b> <br>
  - code to run surface based analysis, including grid mapping

<b> E_other </b> <br>
  - code to extract metrics from regions of interest

<b> GIFs </b> <br>
  - Animations of results in real time

## Requirements:

MATLAB

    MATLAB 2024b 

    SPM25 

    dependencies:

        hMRI-toolbox

        DPABI (V5.1)

        niftiiTools

        io64 (parallel-port driver)

Python (for D_prepro_and_stats_surface/)

    Python 3.10+

    nilearn

    nibabel

    numpy, pandas, scipy

FreeSurfer

    FreeSurfer 7.3.2 (used in D_prepro_and_stats_surface shell scripts)

Other

    Psychtoolbox (for A_experiment)
