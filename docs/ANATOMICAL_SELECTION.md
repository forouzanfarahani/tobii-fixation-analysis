# Anatomical contact selection: how to wire it in

Replaces shank-letter selection with selection by what each contact is
actually in.

## The problem, on NY961 shank B

```
B1   Right-Hippocampus 93%
B2   Right-Hippocampus 100%
B3   Right-Hippocampus 100%
B4   Right-Hippocampus 100%
B5   Right-Cerebral-White-Matter 41% + Right-Inf-Lat-Vent 41%
B6   Right-Cerebral-White-Matter 67% + ctx-rh-fusiform 19%
B7   Right-Cerebral-White-Matter 85%
B8   Right-Cerebral-White-Matter 100%
...
B14  ctx-rh-middletemporal 70%
```

Four structures on one shank. `expandShanks(labels, {'B'})` returns all 14.

## Files

- `selectContactsByAnatomy.m` reads `coordinates.xlsx` and returns contacts
  by region.
- `matchRerefLabels.m` carries that selection through `ieeg_reref`, which
  renames channels.

## Patch to `hga_fixation_face.m`

### Settings block

Replace:

```matlab
shanks      = {'A','B','C','D','E','F'};   % base letters; primes auto-included
```

with:

```matlab
% --- contact selection by ANATOMY, not by shank ---------------------------
% Shanks cross structures. On NY961, shank B runs hippocampus (B1-B4),
% ventricle (B5), white matter (B6-B13), then middle temporal cortex (B14).
% Select by what the contact is in.
anatTargets  = {'HPC','PHG','ENT','AMY'};  % or 'MTL' for all five groups
anatPctThr   = 50;                         % min % of contact inside the region
anatRequireTop = true;                     % region must be the LARGEST assignment
anatHemi     = 'both';                     % 'both' | 'left' | 'right'
coordFile    = fullfile(baseDir, subID, 'anatomy', 'coordinates.xlsx');
```

`coordFile` needs `baseDir`, so put this block after the Paths section, or
move the Paths section up.

### Channel selection

Replace:

```matlab
channels = expandShanks(labels, shanks);
fprintf('Shanks %s -> %d recorded contacts.\n', strjoin(shanks,','), numel(channels));
assert(~isempty(channels), 'No channels to analyze.');
```

with:

```matlab
% Select on the RAW labels (anatomy describes raw contacts), then carry the
% selection through re-referencing.
[wantRaw, anatT] = selectContactsByAnatomy(coordFile, anatTargets, ...
    'PctThreshold', anatPctThr, 'RequireTop', anatRequireTop, ...
    'Hemisphere', anatHemi);
assert(~isempty(wantRaw), 'No contacts matched the anatomical criteria.');

[keepIdx, channels, srcLab] = matchRerefLabels(labels, wantRaw, referencing);
assert(~isempty(channels), 'No re-referenced channels matched the selection.');
fprintf('Anatomy -> %d raw contacts -> %d channels under "%s".\n', ...
    numel(wantRaw), numel(channels), referencing);
```

Note the ORDER. `selectContactsByAnatomy` runs on raw contact labels, so it
must come after `ieeg_common` but the matching must use the labels returned
by `ieeg_reref`. In the current script `ieeg_reref` is called before this
block, so `labels` is already the re-referenced set. That is what
`matchRerefLabels` expects.

### Per-channel loop

The loop already does `ci = find(strcmp(labels, channels{kc}), 1)`, which
still works. Optionally use `keepIdx(kc)` directly instead.

Add the anatomy to the results struct so every figure can state it:

```matlab
    results(end+1) = struct(..., ...
        'anatomy', anatT(strcmp(anatT.label, srcLab{kc}{1}), :), ...
        'srcContacts', {srcLab{kc}});
```

### Save

Add `anatT` to the save call:

```matlab
save(outMat, 'results','channels','anatT','srcLab','referencing', ...
    'anatTargets','anatPctThr','anatRequireTop', ...
    'epochWin','baseWin','hgaFreqs','filterDur','bandNorm','baselineMode', ...
    'nPerm','clusterAlpha');
```

### Remove

`expandShanks` is no longer called. Leave the local function in place or
delete it; it is harmless either way.

## What this returns on NY961 at 50% threshold

21 MTL contacts:

| group | contacts |
|---|---|
| AMY | A1 (52%), A2 (100%), A3 (96%) |
| HPC | B1 (93%), B2, B3, B4 (100%); B'1, B'2, B'3 (100%), B'4 (78%) |
| PHG | D2 (93%), D3 (85%) |
| ENT | E'2 (96%) |
| FUS | D4 (52%), D5 (89%), E2, E3, E4, E5, E'3 |

This matches the anatomy section of `NY961_saccade_theta_HANDOFF.md`.

## Two things this exposes about referencing

**Laplacian drops B1 and B'1.** `ieeg_reref` builds laplacian only for
contacts with neighbours on both sides, so the first hippocampal contact on
each shank is lost.

**Laplacian contaminates B4.** `B4_lap` subtracts the mean of B3 and B5.
B5 is 41% white matter and 41% ventricle. So the deepest hippocampal
laplacian channel is referenced against a non-hippocampal neighbour. The
same applies to B'4, whose neighbour B'5 is white matter plus ventricle.

Bipolar under the both-members rule is cleaner here: B1-B2, B2-B3, B3-B4 are
all hippocampus-to-hippocampus. It keeps 3 channels per shank and never
crosses a structural boundary.

This is a specific, checkable argument for the CMR-primary decision already
in the handoff, and it is worth one line in the methods.

## Threshold sensitivity

Selection is identical at 30% and 50%. At 80% it drops A1, B'4, and D4.
Since 30 and 50 agree, 50 is a safe default. Report whichever you use.

## Git

```
git add src/ieeg/selectContactsByAnatomy.m
git commit -m "selectContactsByAnatomy: pick contacts by FreeSurfer region and percentage, not by shank letter"

git add src/ieeg/matchRerefLabels.m
git commit -m "matchRerefLabels: carry anatomical selection through reref renaming; bipolar requires both members in-structure"

git add src/ieeg/hga_fixation_face.m
git commit -m "hga_fixation_face: select contacts by anatomy instead of shank; save anatomy table with results"

git push
```
