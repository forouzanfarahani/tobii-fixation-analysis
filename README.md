# Tobii Fixation & Saccade Analysis

MATLAB pipeline for turning raw Tobii gaze recordings (120 Hz) from a movie-
viewing experiment into cleaned fixations and saccades, using **ClusterFix**
(König & Buffalo, 2014) for event detection with blink-aware pre- and
post-processing.

## Pipeline

```
_gazedata.mat ─┐
               ├─▶ gazeDataToTable      raw Tobii struct  → tidy per-sample table
_log.mat ──────┘
               ├─▶ loadTobiiTimestamps  timing.TOBII_system_time (movie onset)
               ├─▶ preprocessForClusterFix
               │       • crop 0.2 s before movie onset → end of movie
               │       • interpolate ALL gaps into one continuous trace
               │       • flag gaps ≥ 100 ms (+ edges/margin) in a blink_mask
               ├─▶ ClusterFix           k-means fixation/saccade detection
               └─▶ cleanEventsByBlink
                       • drop saccades overlapping a blink
                       • split fixations into valid parts, discard blink parts
                          ↓
                   results/<name>_fix.mat  +  <name>_QC.png
```

`processMovie` runs the whole chain for one movie; `batchProcess` loops it over
a folder and writes a summary CSV.

## Repository layout

```
src/
  gazeDataToTable.m         Tobii GazeData struct → table (px, pupil, validity, timestamps)
  loadTobiiTimestamps.m     read timing.TOBII_system_time from the _log.mat
  preprocessForClusterFix.m crop, interpolate, build blink_mask
  cleanEventsByBlink.m      remove/split events overlapping blinks
  qcPlotFixations.m         QC overlay (time series + spatial scanpath)
  processMovie.m            per-movie wrapper (extract→…→save+plot)
  batchProcess.m            run over all movies, write summary
external/
  ClusterFix.m              third-party detector (see external/README.md)
examples/
  run_single_movie.m        minimal usage example
data/                       raw *_gazedata.mat / *_log.mat (git-ignored)
results/                    generated .mat and QC .png (git-ignored)
```

## Requirements

- MATLAB with the **Signal Processing Toolbox** (`resample`, `filtfilt`,
  `fir2` — used inside ClusterFix) and **Statistics and Machine Learning
  Toolbox** (`kmeans` — used inside ClusterFix).
- Tested target: recordings sampled at **120 Hz**.

## Expected input format

Per movie, two files that share a stem (`<stem>_gazedata.mat` /
`<stem>_log.mat`):

- **`<stem>_gazedata.mat`** — variable `GazeData`, a struct array (one element
  per sample) with the Tobii Pro SDK fields `LeftEye`/`RightEye`
  (`GazePoint.OnDisplayArea`, `GazePoint.InUserCoordinateSystem`,
  `GazeOrigin.InUserCoordinateSystem`, `Pupil.Diameter`,
  `GazePoint.Validity.value`) and `SystemTimeStamp` (microseconds).
- **`<stem>_log.mat`** — table `timing` with a column `TOBII_system_time`
  (microseconds, **same clock** as `GazeData.SystemTimeStamp`). Most rows are
  `NaN`; the first non-NaN value is treated as movie onset. Also contains
  `cfg` with display geometry (`cfg.disp.width/height` in mm).

If your variable or column names differ, override them:
`processMovie(..., 'TobiiTableVar','timing', 'TobiiTimeCol','TOBII_system_time')`.

## Key design decisions

- **Units: pixels by default.** ClusterFix normalizes its clustering
  parameters, so it runs fine on pixels and outputs are in pixels. Pass
  `'ToDVA', true` to convert to degrees of visual angle (uses
  `cfg.disp` geometry + a viewing distance; default is the median eye-to-gaze
  distance from the data).
- **Cropping.** Analysis starts `PreStim` (default 0.2 s) before the first
  valid `TOBII_system_time` and ends at the last valid one.
- **Gap handling.** Short gaps (`< MaxInterpMs`, default 100 ms) are
  interpolated and kept as valid. Longer gaps are interpolated too — so
  ClusterFix sees a continuous trace and its output indices map 1:1 back onto
  the samples — but are flagged so events over them can be cleaned afterward.
  (ClusterFix itself pchip-fills any NaNs internally, so leaving long gaps as
  NaN would let it fabricate events across blinks; flagging + cleaning avoids
  that.)
- **Blink cleaning.** Saccades touching any flagged sample are removed
  whole; fixations are split into their valid sub-runs (each kept if it still
  meets the 25 ms minimum), with the invalid portion discarded.
- **No blink detector required.** Flagging is driven by Tobii's own
  missing-data / validity gaps. To use a dedicated pupil-based detector
  (Hershman, Henik & Cohen, 2018), pass its onset/offset indices via
  `'BlinkOnsetOffset'`.

## Usage

```matlab
addpath('src'); addpath('external');   % ClusterFix on the path

% one movie
out = processMovie('data/NY931_movie_block_1_movie_1_gazedata.mat', ...
                   'BlinkMarginMs', 25);

% whole dataset
summary = batchProcess('data', 'BlinkMarginMs', 25);
```

See `examples/run_single_movie.m`.

## Citing

Any publication using this pipeline must cite ClusterFix:

> König, S. D., & Buffalo, E. A. (2014). A nonparametric method for detecting
> fixations and saccades using cluster analysis: Removing the need for
> arbitrary thresholds. *Journal of Neuroscience Methods, 227*, 121–131.

Related methods referenced in the code: Hershman, Henik & Cohen (2018),
*A novel blink detection method based on pupillometry noise*,
*Behavior Research Methods, 50*, 107–114.
