# head_direction — facing-direction tuning, cross-validated across runs

Setting `C.GLM.xFoldSymmetry = 1` makes GridCAT run, and its arithmetic is
right for k = 1: sin θ / cos θ modulators, φ on 0–360°, `cos(θ − φ)` in GLM2,
and the within-voxel stability cut scales to 90°, so chance stays 50%. It is
still not a head-direction test:

1. **GLM2 gives the whole ROI one preferred direction.** That is the premise of
   the grid analysis: grid cells in a module share an orientation. Head-direction
   cells do not. Their preferred directions are spread around the circle, so a
   voxel can only carry a small bias of its own, and one φ for the ROI averages
   voxel-specific tuning down to about 1/√n of itself.
2. **Only translate legs carry a direction.** The participant faces a known
   direction for the whole task. The legs are ~200 of its 600 s; the 25°/s
   rotations are ~320 s and get no direction regressor.
3. **The two halves come from one run.** Holding out whole runs is cleaner, and
   here every held-out run is a different route.

These two functions model the facing direction over the whole task and ask, for
each held-out run, whether its tuning points where the other runs' tuning did:
per voxel (head-direction-like) and for the ROI as a whole (GridCAT's question).
Nothing in the pipeline calls them; deleting this folder breaks nothing.

## Run

SPM and the repository root (for `spm_options.m`) on the MATLAB path:

```matlab
addpath('/path/to/spm', '/path/to/Grid-Cell-Pipeline', '/path/to/Grid-Cell-Pipeline/tools/head_direction')
hd_glm('/Volumes/train_juli/SOLIS/GLM_runauto', '/Volumes/train_juli/SOLIS/HD_output_1f')
hd_score('/Volumes/train_juli/SOLIS/HD_output_1f', '/Volumes/train_juli/SOLIS/GLM_runauto/ROI')
```

`hd_glm` takes ~45 s and ~70 MB per session on a laptop. Options:
`'Fold'` (1; 2 tests axis tuning), `'Periods'` (event types that carry the
direction; `{'translate'}` is GridCAT's choice), `'Prefix'` (`'au'`,
unsmoothed), `'Subjects'`, `'Sessions'`.

## The model

One SPM model per session, each run its own SPM session: `rotate`, `stand`,
`translate` as conditions (as in GridCAT), `hd_sin1` / `hd_cos1`, and the six
motion parameters. TR, high-pass filter, microtime, masking threshold and
derivatives come from `spm_options.m`.

θ(t) is the facing direction on SPM's microtime grid: 0° at the start, the
leg's heading over stand–translate–stand, and a sweep along the shorter arc
through each rotation at the run's own speed (the median over its turns; a
rotation that ran a whole turn long is swept the long way). sin(kθ) and cos(kθ)
are mean-centred over the task, zero after it, convolved with SPM's canonical
HRF and sampled exactly as SPM samples its conditions. Checked on sub-01s17
ses-01: the convolution and event placement reproduce SPM's own condition
columns to 0, and an independent re-derivation of θ(t) correlates 0.9998 with
the fitted columns.

## Output

`hd_scores.csv`, one row per session × ROI × held-out run:

| column | meaning | null |
|---|---|---|
| `shared` | held-out tuning, % signal, along ONE direction for the ROI (the mean of the other runs). GridCAT's question. | 0 |
| `voxelwise` | held-out tuning along EACH voxel's own direction from the other runs. The head-direction question. | 0 |
| `agree` | mean cos of the held-out vs training angle, amplitude ignored (1 = identical) | 0 |
| `shared_deg` | the ROI's training direction (0–360/k) | — |
| `n_voxels` | voxels used | — |

The held-out run shares no data with the training runs, so the null is exactly
0 whatever the noise or smoothing does. That makes these immune to the two
problems GridCAT's stability numbers have here (the 50% line and the
smoothing-made Rayleigh z). Each value is a mean over one session's voxels: test
across subjects, never across voxels. `hd_score` prints that test.

`<sub>_<ses>_HD/hd_voxelwise.nii` maps `voxelwise` per voxel (mean over held-out
runs).

## Reading it

- **`back` is the positive control**: the rear 30% of the brain along the
  scanner's y axis, mostly visual cortex. The scene changes with facing
  direction, so it must be tuned. If `back` is not clearly positive, the model
  or the timing is wrong and nothing else is worth reading. The whole brain is
  no use as a control: the ~70% without visual input dilutes it to nothing.
- **`voxelwise` > 0 with `shared` ≈ 0** is the head-direction-like pattern.
  `shared` > 0 says the voxels prefer one common direction.
- **What is in view is the confound, not noise.** A voxel driven by the scene
  is tuned to facing direction too. Training and test runs are different routes,
  so a view tied to one place does not carry over, but distal landmarks do, and
  those anchor real head-direction cells as well: this design cannot separate
  the two. A `shared_deg` that is the same in every subject points at the
  environment.
- Smoothing changes nothing about the null but mixes neighbouring voxels'
  directions, which is the opposite of what a voxel-specific test needs: keep
  `'au'`.

## Reference run: SOLIS s17, 2026-11-30

6 subjects × 3 sessions, `au`, `/Volumes/train_juli/SOLIS/HD_output_1f`.
Mean over subjects, t over the 6:

| ROI | shared % | voxelwise % | agree |
|---|---|---|---|
| back | −0.007 (t −0.6) | +0.030 (t 3.2) | +0.066 (t 5.4) |
| ErC bilat | −0.011 (t −0.3) | −0.007 (t −0.8) | −0.015 (t −1.4) |
| ErC left | −0.060 (t −1.6) | +0.038 (t 2.5) | +0.045 (t 1.6) |
| ErC right | +0.000 (t 0.0) | −0.042 (t −3.0) | −0.062 (t −3.8) |

Visual cortex is tuned voxel by voxel with no shared direction: the pattern an
ROI-wide φ cannot see. With `'Periods', {'translate'}` (`HD_output_1f_translate`)
the same control drops to voxelwise t 2.1, agree t 3.6, so the rotations add
signal. Random 14-voxel clusters elsewhere reach |t| ≥ 3.0 in 2.4% of draws
(t with 5 df predicts 3.0%), so the t-test is calibrated. Bilateral ErC could
have detected voxelwise tuning of ~0.03% (the size seen at the back) with ~80%
power; one hemisphere needs ~0.05%.
