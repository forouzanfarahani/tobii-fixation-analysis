# Tobii Fixation & Saccade Analysis

MATLAB pipeline for turning raw Tobii gaze recordings (120 Hz) from a movie-
viewing experiment into cleaned fixations and saccades, using **ClusterFix**
(König & Buffalo, 2014) for event detection with blink-aware pre- and
post-processing. Includes a downstream stage that categorizes each fixation as
on-face vs non-face against per-frame face annotations.

## Pipeline

```
_gazedata.mat ─┐
               ├─▶ gazeDataToTable      raw Tobii struct → tidy per-sample table
_log.mat ──────┘
               ├─▶ loadTobiiTimestamps  timing.TOBII_system_time + movie duration
               ├─▶ preprocessForClusterFix
               │       • crop 0.2 s before movie onset → onset + movie duration
               │       • interpolate ALL gaps (pchip, matching ClusterFix)
               │       • flag gaps ≥ 100 ms (+ edges/margin) in a blink_mask
               ├─▶ ClusterFix           k-means fixation/saccade detection
               ├─▶ cleanEventsByBlink
               │       • drop saccades overlapping a blink
               │       • split fixations into valid parts, discard blink parts
               └─▶ eventsToTable         tidy events with real timing (s, µs, ms)
                          ↓
              sac_fix/<stem>_fix.mat  +  <stem>_events.csv  +  <stem>_QC.png

then, per movie (optional downstream stage):

_fix.mat + face_*.csv (VIA) + _log.mat
               └─▶ categorizeFixationsFace   on-face vs non-face per fixation
                          ↓
              <stem>_face.mat / _face.csv  +  <stem>_face_QC.png
```

`processMovie` runs the core chain for one movie; `batchProcess` loops it over a
folder and writes a summary CSV. `categorizeFixationsFace` is the face stage.

## Repository layout

```
src/
  gazeDataToTable.m          Tobii GazeData struct → table (px, pupil, validity, timestamps)
  loadTobiiTimestamps.m      read timing.TOBII_system_time + cfg.movie.duration
  preprocessForClusterFix.m  crop, interpolate (pchip), build blink_mask
  cleanEventsByBlink.m       remove/split events overlapping blinks
  eventsToTable.m            fixation/saccade events with real timing (+CSV)
  qcPlotFixations.m          QC overlay (time series + scanpath in screen box)
  processMovie.m             per-movie wrapper (extract→…→save+plot)
  batchProcess.m             run over all movies (3 folders), write summary
  loadFaceAnnotations.m      parse VIA face-annotation CSV → per-frame boxes
  categorizeFixationsFace.m  label fixations on-face / non-face (+QC overlay)
external/
  ClusterFix.m               third-party detector (see external/README.md)
examples/
  run_batch.m                batch usage example (three-folder layout)
data/                        raw *_gazedata.mat / *_log.mat (git-ignored)
results/                     generated .mat and QC .png (git-ignored)
```

## Requirements

- MATLAB with the **Signal Processing Toolbox** (`resample`, `filtfilt`,
  `fir2` — used inside ClusterFix) and **Statistics and Machine Learning
  Toolbox** (`kmeans` — used inside ClusterFix).
- Tested target: recordings sampled at **120 Hz**.

## Expected input format

Per movie, two files that share a stem (`<stem>_gazedata.mat` /
`<stem>_log.mat`), plus an optional face-annotation CSV for the face stage.

- **`<stem>_gazedata.mat`** — variable `GazeData`, a struct array (one element
  per sample) with the Tobii Pro SDK fields `LeftEye`/`RightEye`
  (`GazePoint.OnDisplayArea`, `GazePoint.InUserCoordinateSystem`,
  `GazeOrigin.InUserCoordinateSystem`, `Pupil.Diameter`,
  `GazePoint.Validity.value`) and `SystemTimeStamp` (microseconds).
- **`<stem>_log.mat`** — table `timing` with column `TOBII_system_time`
  (microseconds, **same clock** as `GazeData.SystemTimeStamp`), and `cfg` with
  `cfg.movie` (`width`, `height`, `fps`, `duration`) and display geometry
  (`cfg.disp.width/height` in mm). See "Timing notes" below.
- **Face annotations** (face stage) — a VGG Image Annotator (VIA) CSV export:
  one row per region, frame in the filename (`frame_N.jpg`, 0-based), box in
  `region_shape_attributes` JSON (`{"name":"rect","x":..,"y":..,"width":..,
  "height":..}`) in MOVIE pixels. No-face frames are `region_count=0` rows;
  multiple faces per frame are multiple rows.

If your variable/column names differ, override them:
`processMovie(..., 'TobiiTableVar','timing', 'TobiiTimeCol','TOBII_system_time')`.

## Timing notes (important)

- **Movie onset** = first non-NaN `TOBII_system_time` (logged at frame 1).
  `TOBII_system_time` is logged only on ~1 Hz trigger frames (most rows NaN).
- **Crop window** starts `PreStim` (default 0.2 s) before onset and ends at
  `onset + cfg.movie.duration` (+ optional `PostStim`). The end is anchored to
  the movie duration rather than the last trigger, because the last trigger can
  fall up to ~1 s before the true movie end and would clip the tail.
- The Psychtoolbox flip columns (`VBL`, `StimulusOnset`, `FlipTimestamp`,
  `timeindex`) can be **degenerate** (frozen / near-zero, many `Missed`) in
  these logs. Use `TOBII_system_time` for alignment; do not rely on the PTB
  columns.
- Sanity check per subject: `rawTable.timestamp` should bracket the Tobii
  window — `rt.timestamp(1) <= tt(1)` and `rt.timestamp(end) >= tt(end)`.

## Key design decisions

- **Units: pixels by default.** ClusterFix normalizes its clustering
  parameters, so it runs fine on pixels and outputs are in pixels. Pass
  `'ToDVA', true` to convert to degrees of visual angle (uses `cfg.disp`
  geometry + a viewing distance; default is the median eye-to-gaze distance).
- **Gap handling / fill.** Short gaps (`< MaxInterpMs`, default 100 ms) are
  interpolated and kept valid. Longer gaps are interpolated too — so ClusterFix
  sees a continuous trace and its output indices map 1:1 back onto the samples —
  but flagged so events over them are cleaned afterward. Interior gaps are
  filled with **pchip** (`FillMethod`, default `'pchip'`), identical to
  ClusterFix's internal `fillmissing`, so its own fill becomes a no-op.
- **Blink cleaning.** Saccades touching any flagged sample are removed whole;
  fixations are split into their valid sub-runs (each kept if it still meets the
  25 ms minimum), with the invalid portion discarded.
- **No blink detector required.** Flagging is driven by Tobii's own missing-data
  gaps. To use a pupil-based detector (Hershman, Henik & Cohen, 2018), pass its
  onset/offset indices via `'BlinkOnsetOffset'`.
- **Events table.** `eventsToTable` writes one row per fixation/saccade with
  `start_idx`/`end_idx`, `start_tobii_us`/`end_tobii_us` (absolute Tobii time,
  for frame alignment), `start_s`/`end_s` (relative to movie onset), `dur_ms`,
  fixation mean `x`/`y`, saccade endpoints + `amplitude`, and a `split` flag.
- **QC scanpath.** The spatial panel is pinned to the screen box `[0 screenW] ×
  [0 screenH]` (16:9, so no `axis equal`); out-of-bounds fixations sit visibly
  outside the drawn screen rectangle.
- **Face categorization coordinate transform.** `movies_task.m` draws the movie
  native-size and **centered** (no destination rect), so movie→screen is a
  **translation** by `(screen − movie)/2`, NOT a scale. Boxes are offset (e.g.
  a 1280×720 movie on 1920×1080 → +320, +180); movie size/fps are read from
  `cfg.movie`. Face membership uses the fixation **mean position** at the
  fixation's **midpoint frame**, with a padding `Margin` (default 25 px).

## Usage

### Core pipeline

Gaze files, log files, and results live in three separate folders. Files are
matched by stem: `<stem>_gazedata.mat` ↔ `<stem>_log.mat` ↔ `<stem>_fix.mat`.

```matlab
addpath('src'); addpath('external');   % ClusterFix on the path

gazeDir = 'D:\Data\eyetracking_data\gazePoint';
logDir  = 'D:\Data\eyetracking_data\logFile';
outDir  = 'D:\Data\eyetracking_data\sac_fix';

% Batch. Finished movies (those with a <stem>_fix.mat in outDir) are skipped,
% so you can re-run to resume after an interruption.
summary = batchProcess(gazeDir, logDir, outDir, 'BlinkMarginMs', 25);

% Force a full reprocess:
summary = batchProcess(gazeDir, logDir, outDir, 'Overwrite', true);

% One movie:
out = processMovie('D:\...\gazePoint\NY931_movie_block_1_movie_1_gazedata.mat', ...
                   'LogDir', logDir, 'OutDir', outDir, 'BlinkMarginMs', 25);
```

`batchProcess` writes `<outDir>/batch_summary.csv` (per-movie fixation/saccade
counts, blink %, status `ok`/`skipped`/error). Each movie also gets
`<stem>_fix.mat`, `<stem>_events.csv`, and `<stem>_QC.png`. See
`examples/run_batch.m`.

### Face categorization (per movie)

```matlab
[fixTable, summary] = categorizeFixationsFace( ...
    'D:\...\sac_fix\NY924_movie_block_2_movie_2_fix.mat', ...   % our pipeline output
    '...\Faces\face_block_2_movie_2_annotations.csv', ...       % VIA annotations
    'D:\...\logFile\NY924_movie_block_2_movie_2_log.mat', ...   % for cfg.movie
    'Margin', 25, 'QCFrames', 3, 'OutDir', 'D:\Data\Processed_Data');
```

Produces `<stem>_face.mat`/`_face.csv` (per-fixation `onset_s`, `dur_ms`, `x`,
`y`, `frame`, `on_face`, `in_movie`) and a summary (proportion of fixations and
of fixation *time* on faces). **Check `<stem>_face_QC.png` first** — it overlays
face boxes (+margin) and on-face fixations on a few frames so you can confirm the
movie→screen alignment before trusting the numbers. The function warns if the
annotation resolution does not match the movie size (boxes in the wrong space).

## Citing

Any publication using this pipeline must cite ClusterFix:

> König, S. D., & Buffalo, E. A. (2014). A nonparametric method for detecting
> fixations and saccades using cluster analysis: Removing the need for
> arbitrary thresholds. *Journal of Neuroscience Methods, 227*, 121–131.

Related methods referenced in the code: Hershman, Henik & Cohen (2018),
*A novel blink detection method based on pupillometry noise*,
*Behavior Research Methods, 50*, 107–114.
