# Code map

What every file in this repository does, in one line each.

`README.md` is the *tutorial* for the eye-tracking pipeline — read it first if you
want to run the gaze processing end to end. This file is the *index*: it covers
everything, including all of `src/ieeg/`, which the README does not mention at all.

Line counts are as of the last update to this file and are there to give a sense of
weight, not as a contract.

---

## Where things live

```
src/                    eye-tracking: gaze -> fixations/saccades -> face labels
src/ieeg/               everything electrophysiological
src/ieeg/make_figrues/  figure scripts for talks and papers
examples/               short runnable entry points
docs/                   longer prose notes
external/               third-party code (ClusterFix, Unfold), not tracked here
data/  results/         inputs and outputs, not tracked
```

Most analysis paths start in `src/` (to get fixation times) and continue in
`src/ieeg/` (to get neural data locked to those times). The two halves talk to each
other through CSV files: `face_fix/` (fixation onsets with an on-face label) and
`sac_fix/` (the raw fixation/saccade event table).

---

## Eye-tracking core — `src/`

The chain is: **`gazeDataToTable` -> `loadTobiiTimestamps` -> `preprocessForClusterFix`
-> ClusterFix -> `cleanEventsByBlink` -> `eventsToTable` -> `categorizeFixationsFace`.**
`processMovie` runs that whole chain for one movie; `batchProcess` runs `processMovie`
over a folder.

### Pipeline

| File | Lines | What it does |
|---|---|---|
| `gazeDataToTable.m` | 102 | Tobii SDK `GazeData` struct -> tidy table (one row per sample). |
| `loadTobiiTimestamps.m` | 75 | Per-frame Tobii timestamps and movie duration from the log file. |
| `preprocessForClusterFix.m` | 212 | Crop to the movie, interpolate gaps (pchip), build `blink_mask`. |
| `cleanEventsByBlink.m` | 118 | Drop or split fixations/saccades that overlap a blink. |
| `eventsToTable.m` | 84 | ClusterFix output -> tidy events table with real timestamps. |
| `categorizeFixationsFace.m` | 328 | Label each fixation on-face / non-face / ambiguous at its midpoint frame. |
| `loadFaceAnnotations.m` | 67 | Parse the VIA annotation CSV into per-frame face boxes. |
| `processMovie.m` | 135 | End-to-end for a single movie. |
| `batchProcess.m` | 108 | Run the pipeline over a folder; skips movies already finished. |
| `batchFaceCategorize.m` | 108 | Run face categorization over every already-processed movie. |

### Quality control and reports

| File | Lines | What it does |
|---|---|---|
| `qcPlotFixations.m` | 111 | Scanpath overlay for a quick eyeball of one movie. |
| `inspectDetection.m` | 186 | Interactive viewer to judge whether fixation/saccade detection is sane. |
| `inspectAssignment.m` | 139 | Interactive check of on-face labels against the actual video frames. |
| `eye_event_histograms.m` | 167 | Saccade interval, saccade amplitude and fixation duration distributions, per subject plus NY/H group averages. |
| `face_fixation_counts.m` | 86 | Per-participant, per-movie counts of on-face / non-face / ambiguous fixations. |
| `faceDwellReport.m` | 171 | Structure of gaze bouts ("dwells") on a face, before any iEEG is involved. |
| `faceFixDurationReport.m` | 188 | Fixation-duration distribution and how many trials a duration/overlap gate would cost. |
| `faceSizeReport.m` | 213 | Face-size distribution and what a small-face filter would cost. |
| `faceNearMissReport.m` | 168 | Are small faces genuinely unwatched, or just undetected by the annotator? |

---

## iEEG — `src/ieeg/`

### Shared front end

Almost every iEEG script starts by calling `ieeg_common` to get filtered data, then
`ieeg_reref` to choose a reference. `resolveEdfPath` is what makes the first step
survive the file naming in the raw data folders.

| File | Lines | What it does |
|---|---|---|
| `ieeg_common.m` | 138 | Load an EDF, cut a window, drop non-iEEG channels, notch line noise. Defaults: `PadSec 0`, `TargetFs []`, `NotchFreqs [60 120 180]`, `NotchQ 35`. |
| `resolveEdfPath.m` | 384 | Find the EDF for a subject/block, or fail loudly. Handles combined blocks, wrong folders, "Part" in the name, `_512.EDF` decimated copies, archived duplicates, and 144-166 byte placeholder files. |
| `loadMovieWindow.m` | 67 | Pull the EDF window for one movie using `film_times`. |
| `tobiiToEDF.m` | 31 | Single-anchor clock map from Tobii time to EDF time. |
| `ieeg_reref.m` | 127 | Re-reference: monopolar, median (CMR), bipolar, laplacian, or white-matter. |
| `buildWmRefMap.m` | 236 | Automatically pick a white-matter reference contact per shank. |
| `computeHGA.m` | 126 | Broadband high-gamma amplitude by sub-band filter-Hilbert. |
| `epochHGA.m` | 103 | Epoch two conditions against a *pooled* baseline. |
| `matchByDuration.m` | 65 | Duration-matched subsampling of trials. **Call per subject, not on a pooled set.** |
| `selectContactsByAnatomy.m` | 298 | Select contacts by the region they sit in rather than by shank letter. See `docs/ANATOMICAL_SELECTION.md`. |
| `matchRerefLabels.m` | 82 | Carry an anatomical selection through re-referencing. A bipolar pair survives only if *both* contacts qualify. |
| `exportMTLContacts.m` | 156 | MTL contact census across subjects -> xlsx. |
| `pacTortMI.m` | 34 | Modulation index, Tort et al. (2010). |
| `eeg_checkset.m` | 14 | No-op EEGLAB shim so Unfold runs without EEGLAB installed. |

### Raw (non-deconvolved) high gamma

These average high gamma locked to an event without correcting for overlapping
events. Fast, easy to read, and confounded — the fixation-locked ones are the
comparison point for the deconvolution below, not the result.

| File | Lines | What it does |
|---|---|---|
| `hga_fixation_face.m` | 390 | Fixation-locked face vs non-face HGA, one movie. Carries an explicit overlap caveat. |
| `hga_fixation_face_pooled.m` | 399 | Same, pooled across movies at the epoch level. This produces the `*_hga_face_pooled_amb-face.mat` files. |
| `hga_cutfix_face.m` | 662 | Restricted to the first fixation after a scene cut, where overlap is minimal. |
| `hga_saccade_control.m` | 332 | **Positive control.** Saccade-locked HGA — if this is flat, something upstream is broken. |
| `hga_prevfix_diagnostic.m` | 359 | Is the pre-fixation structure just the previous fixation's response? |
| `hga_unfold_face.m` | 653 | Earlier deconvolution attempt, `y ~ 1 + isFace + prevIsFace + spl(isiPre, df)`. Superseded by the cascade below. |

### Deconvolution (Unfold)

The current main analysis. `unfold_cascade_face.m` fits a cascade of three event
types — scene cut, saccade, fixation — each with its own kernel, so that overlapping
responses are separated rather than averaged together.

| File | Lines | What it does |
|---|---|---|
| `unfold_cascade_face.m` | 1641 | **The main script.** Cut/saccade/fixation cascade decomposition. Fixation model `y ~ 1 + isFace + sacLeft + spl(sacAmp,5) + spl(isiPre,4) + movD1 + movD2`; cut model `y ~ 1`. Outputs `<SUB>_b2_m1-2-3_cascade_<suffix>.mat` with `betaFace`, `rerpT`, `channels`. |
| `batch_cascade_face.m` | 134 | Batch driver. Takes a `BATCH` struct with fields `subID, block, movies, referencing, nBoot, bootWorkers, anatTargets, ridgeLambda, isiSplineDf`. |
| `unfold_cut_fix_face.m` | 860 | Earlier cut + fixation only version, no saccade kernel. |
| `unfold_saccade_theta.m` | 781 | Deconvolved saccade-locked theta, with an overlap-corrected time-frequency representation. |
| `theta_cutfix_face.m` | 507 | Morlet theta/TFR at the first fixation after a cut. Explains in its header why `computeHGA`'s FIR approach is wrong for theta. |

**Two preprocessing paths exist** and produce different file suffixes:

- `spl4_cut_bipolar` — per-movie fits at 2048 Hz (the older path)
- `spl4_cut_catmi_fs512_bipolar` — movies concatenated into one fit, downsampled to 512 Hz (the current path)

### Re-referencing and artifact comparison

Written to answer "does this result depend on the reference or on ICA?"

| File | Lines | What it does |
|---|---|---|
| `compare_reref_theta_pooled.m` | 727 | Reference comparison, pooled, **ICA-free**. The build to prefer. |
| `compare_reref_ica_theta.m` | 412 | Reference x ICA comparison, single movie. |
| `compare_reref_ica_theta_pooled.m` | 948 | Reference x ICA comparison, pooled across movies. |
| `compare_shift_itpc.m` | 97 | Did shifting the ClusterFix onset estimate improve ITPC? |
| `extract_peak_itpc.m` | 101 | Tabulate peak theta ITPC across ISI-gate settings. |
| `saccade_theta.m` | 747 | Saccade-locked theta and ITPC, single movie. |

### Interictal discharges

Run in this order: detect -> filter -> review or scroll.

| File | Lines | What it does |
|---|---|---|
| `detectIEDs.m` | 260 | Two detectors in parallel: `findIEDs`/`findRipples_a`, and `spike_detector_hilbert_v23` (Janca et al., 2015). |
| `filterIEDs.m` | 155 | Rule-based cleanup of the detections -> `*_clean.csv`. |
| `reviewIEDs.m` | 251 | Snippet montages plus detector-agreement summary. |
| `scrollIEDs.m` | 263 | Interactive scroll-through curation. |

### Data inspection

| File | Lines | What it does |
|---|---|---|
| `inspect_channels_movie.m` | 89 | Channel quality summary and `ft_databrowser` launch. |
| `inspect_spectra_movie.m` | 99 | Welch PSD per channel. |

### Decoding and coupling

| File | Lines | What it does |
|---|---|---|
| `decode_face.m` | 501 | Single-trial face decoding and trial-to-trial variability. Pre-event accuracy is the critical control. |
| `amyFusCoupling.m` | 335 | Amygdala-fusiform phase-amplitude and amplitude-amplitude coupling, with `'fixation'` or `'dwell'` epoching. |

### Figures — `src/ieeg/make_figrues/`

| File | Lines | What it does |
|---|---|---|
| `fig_naive_vs_unfold.m` | 496 | Raw fixation-locked average vs the deconvolved face kernel, plus the eye-movement differences between face and non-face fixations that explain the amplitude gap. Runs bare, no toolboxes. |
| `fig_repro_check.m` | 277 | Cross-subject reproducibility check of the face kernel. |
| `slide3_flatness_fig.m` | 70 | Per-contact pre/post flatness ratio across three model variants. |
| `slide5_lead_fig.m` | 59 | NY961 lead contact B2-B3 against noise contact B'1-B'2. |

Other figure scripts sit one level up in `src/ieeg/`:

| File | Lines | What it does |
|---|---|---|
| `make_deck_figures.m` | 229 | NY961 discussion-deck PNGs. |
| `make_slide_figures.m` | 361 | Slide-sized single-panel replots. |
| `replot_unfold.m` | 227 | Redraw figures from a saved `*_unfold_compare.mat` without refitting. |

---

## `examples/`

| File | Lines | What it does |
|---|---|---|
| `run_single_movie.m` | 32 | Process one movie end to end. |
| `run_ied_NY945.m` | 30 | IED detection for one subject. |
| `run_mtl_census.m` | 22 | MTL contact census across subjects. |

## `docs/`

| File | What it covers |
|---|---|
| `ANATOMICAL_SELECTION.md` | How to replace shank-letter contact selection with selection by the region each contact actually sits in. Opens with the NY961 shank B case. |
| `CODE_MAP.md` | This file. |

---

## Housekeeping

Things that are in the tree but should not be trusted or read as current:

- `src/ieeg/*.bak_*` — 8 backups of `unfold_cascade_face.m`, 2 of `batch_cascade_face.m`,
  plus `ieeg_common.m.bak_predownsample` and `resolveEdfPath.m.bak_v1`. History lives in
  git; these can go.
- `src/ieeg/New folder/saccade_theta.m` (578 lines) — a stray copy. The live version is
  `src/ieeg/saccade_theta.m`.
- `partest_tmp.m` (repo root, 11 lines) — a scratch test of whether `parfor` inside a
  script can resolve that script's local functions.
- `_to_delete/` — staging area for files being removed.
- `README.md` points at `examples/run_batch.m`, which does not exist. Use
  `batchProcess.m` directly.
- The figure folder is spelled `make_figrues`. Renaming it means touching any script
  that adds it to the path.
