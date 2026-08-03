# External dependencies

Third-party code the pipeline depends on but does **not** redistribute. Nothing
in this directory is tracked by git; fetch each dependency yourself and drop it
here before running anything.

## ClusterFix.m — required

Non-parametric fixation/saccade detector. Every entry point in this pipeline
calls it, so without this file nothing runs.

**Get it from** https://buffalomemorylab.com/clusterfix and place the file at
`external/ClusterFix.m`. `addpath('external')` (as in `examples/run_single_movie.m`)
then makes it visible.

- Authors: Seth D. König & Elizabeth A. Buffalo.
- The copy this project was developed against also carries modifications by
  Simon Henin (July 2021): a resample fix for sampling rates that are not
  multiples of 1000 Hz, and `fillmissing` for NaN handling. Without them,
  non-1000 Hz recordings need checking by hand.
- License: BSD-style. Redistribution with or without modification is permitted
  provided the copyright notice in the file header is retained — so keep that
  header intact if you pass the file on. It is left out of this repository by
  choice, not by obligation.
- Requires the Statistics and Machine Learning Toolbox (`kmeans`) and the
  Signal Processing Toolbox (`fir2`).

**Citation requirement.** Any published result that uses ClusterFix must cite:

> König, S. D., & Buffalo, E. A. (2014). A nonparametric method for detecting
> fixations and saccades using cluster analysis: Removing the need for
> arbitrary thresholds. *Journal of Neuroscience Methods, 227*, 121–131.
> https://doi.org/10.1016/j.jneumeth.2014.01.032
