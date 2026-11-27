# Validation and tests of EEGSourceFC

## Tests

```matlab
results = runtests('tests');  table(results)
```

No data are needed: the recordings are simulated on the pipeline's forward
model.

- `test_static_estimators`: every connectivity measure against its direct
  formula, on one piece and on several; the known couplings (lagged,
  zero-lag, independent); the split halves, and the window mean's halves
  in blocks of each measure's windows; the measures equal the
  whole-recording outputs of the sliding-window functions.
- `test_static_settings`: the static settings and their checks (the
  defaults, the warning for settings of the windows, the scout function,
  `S.lcmv_kappa`, dwPLI in bands anchored on the alpha frequency without a
  warning: its epochs are those of the band at IAF 10 Hz), the outputs
  folder, what changes the cache keys.
  `test_template`: this folder's template and the examples.
- `test_static_stage1`: stage 1 on simulated recordings in a BIDS layout:
  the outputs, the cache (skipped when nothing changed, redone when a
  setting changes), the same recording in EEGLAB, BrainVision, EDF and BDF
  formats, the individual bands of a recording without alpha, flat
  channels and channel subsets, the data rank (recordings with 20 and 50
  of their 64 dimensions removed; reused outputs without a rank get it,
  nothing recomputed), a boundary event, LCMV's filters with
  `S.lcmv_kappa` against the beamformer formula on data of rank 40 on 64
  channels, seven measures through stage 1 (the stored matrices equal
  `static_connectivity` of the stored region time series), and the five
  scout functions (mean, PCA, max, power, RMS) against their definitions
  and through stage 1; a cortex whose normals have random lengths gives
  the same regions as with unit normals.
- `test_static_statistics`: the features against their definitions, the
  graph metrics against the Brain Connectivity Toolbox (when installed),
  the reliability (computed only with both halves in at least half of the
  recordings), and the enrichment, NBS and its figures on synthetic
  matrices with a planted network; temporal channels named T3/T4, groups
  from the IDs, the sample-size report, the channel sets of a cap without
  10-20 names.
- `test_static_decisions`: the adjustment over families (selection,
  `p_bb`, a test without a p, the Simes branch, the Monte Carlo interval)
  and the NBS q over a run, by hand; the families counted before the
  tests; the spin permutations (against the brute-force matching); the
  coding and choice of covariates; the NBS component size `'intensity'`;
  and the window-mean configuration (four feature families) end to end.
- `test_static_integration`: both steps and the PSD analysis on a BIDS
  dataset (three file formats, `participants.tsv`), run by
  `run_full_pipeline` (the order of the stages, numbered 1–3, its `'from'`
  and `'to'`, its errors, the PSD analysis switched off, its outputs); the
  warning for the window mean of phase measures, once per run; the
  provenance of the statistics. Its test of the brain network states, a
  stage this pipeline does not have, is skipped here by design.
- `test_static_ground_truth`: 16 + 16 recordings with stronger DMN
  coupling in one group, and a null dataset without it; what both steps
  recover (below).
- `test_psd`: the PSD analysis (`docs/psd.md`): Welch's scaling and cuts
  (one piece equals MATLAB's `pwelch`), specparam and the band measures on
  synthetic spectra, the cluster test on a planted cluster, on noise and
  against FieldTrip's own `clusterstat`, the neighbours of channels and
  regions, the region signals against stage 1's saved scouts, the region
  signals' point spread (`psd_point_spread`: values worked out by hand; on
  the template head, with eLORETA, LCMV and free orientation, the rank of
  each region's own signal for a source at its centre, simulated through
  the region signals' code; a head whose normals have random lengths
  gives the same region signals, with a warning), the
  settings' checks, and the whole step on 8 + 8 simulated recordings with
  a planted occipital alpha increase that a score follows. The channels'
  cross-spectra (their diagonal is `pwelch`'s, to 1e-12) give the power
  of every source point: equal to the spectrum of each source's own
  signal (to 1e-9) for eLORETA, wMNE and LCMV, normal and free
  orientation (the sum of the three); equal to FieldTrip's eLORETA source
  power from the same cross-spectra (`ft_inverse_eloreta`, to 1e-10;
  with free orientation FieldTrip keeps the dominant orientation, between
  a third of the sum and the sum) and to Brainstorm's PSD of the source
  map and of a scout (`process_psd` on the imaging kernel); a region's
  signal never has more power than the mean of its sources'.
- `test_anatomy`: the other head models (`docs/anatomy.md`) on two
  simulated recordings: a head folder holding the shipped ICBM152's files
  gives exactly the shipped results; individual heads, the fallback, a
  missing folder or file; atlases by name and their order; the settings;
  a leadfield made again when its head changes; a cap given as a CSV of
  21 of the ASA 10-05 positions gets the shipped cap's leadfield at these
  positions, computed with OpenMEEG (only with `OPENMEEG_PYTHON`: below);
  `make_anatomy` with
  Brainstorm's ICBM152 template gives the shipped cortex, scalp, atlas and
  cap (skipped without Brainstorm's ICBM152 template, which a git copy of
  Brainstorm lacks: below).
- `test_tangential_gain`: the 343-electrode cap's shipped gain along two
  tangents of each source (wMNE's depth weights use it with the normal
  gain), against eight sources computed again with OpenMEEG (only with
  `OPENMEEG_PYTHON`: below).
- `test_guards`: each stop and warning made to happen and checked: a
  subject table as a tab-separated file with decimal commas, numbers read
  as missing values; a stage-1 output without its summary computed again,
  eLORETA's convergence read from FieldTrip and a warning when it had not
  converged; the PSD analysis with little data in its segments, a share
  of data used or of poor fits that differs between the groups, a fit
  range above the sampling rate allows; negative amplitude-correlation
  edges; a toolbox without a licence; Brainstorm's own specparam
  (`process_fooof`) before FieldTrip's copy on the path.
- `test_reference_connectivity`: PLV, ciPLV, wPLI, PLI (whole recording
  and windows) against Brainstorm's `process_plv1n`, AEC against
  Brainstorm's `bst_henv` and FieldTrip's `amplcorr`, the leakage-corrected
  AEC against ROInets (equal to 7 × 10⁻¹⁴; with
  `S.aec_orth_regression = 'window'`, each window against ROInets'
  `householder_orthogonalise` of its samples). dwPLI (computed by FieldTrip,
  epochs of 6 cycles of the band centre as trials: `ft_freqanalysis`
  mtmfft with a Hanning taper, `ft_connectivity_wpli` with `debias`, the
  mean over the band's Fourier frequencies) against FieldTrip's own entry
  points on the same epochs (`ft_freqanalysis`,
  `ft_connectivityanalysis` `wpli_debiased`): equal over the whole
  recording (largest difference 0) and in each of 8 windows of 20 s
  (3 × 10⁻⁸, single precision); against FieldTrip's usual dwPLI of the
  broadband signals, r 1.000 over the edges, largest difference 0.027.
  `test_static_estimators` also checks it against Vinck et al.'s (2011)
  formula written without FieldTrip (10⁻¹⁰, whole recording, 2 s or
  10-cycle epochs, windows), and its `test_debiased_wpli` that it is about 0
  without coupling (200 s of simulated 8–12 Hz noise: 0.000, SD 0.005).
  The wMNE kernel (`+wmne/ComputeWMNE.m`) against Brainstorm's minimum
  norm (`bst_inverse_linear_2018`, the same depth weighting, SNR and noise
  covariance): equal to 1e-12 with free orientations and with the normals
  as stage 1 runs it, on the 61-channel cap and on 61 channels of the
  343-electrode cap (`test_wmne_equals_brainstorm_minnorm`). With the
  normals each source's depth weight comes from its gain in three
  orientations, as in Brainstorm and MNE-Python; the 343-electrode cap's
  leadfield is shipped along the normals, so its gain along two tangents
  of each source is shipped too
  (`ftLeadfield_ASA_10-05_343_tangential.mat`, single precision; with the
  normal gain it gives the three orientations of a new BEM computation to
  3e-8). Before 1.4.0 the depth weights came from the gain along the
  normal alone (on the 61-channel cap they correlated 0.88 with
  Brainstorm's, each source's scale 0.44 to 1.34 times Brainstorm's).
- `test_static_estimators`, `test_static_settings`, `test_static_stage1`,
  `test_static_integration`: the window mean (`S.static_matrices`) equals
  that of a run with windows; window sizes from cycles or a fixed length,
  the overlaps, the AEC windows; no window fits: NaN and the reason; the
  settings and the keys; end to end, saved with its split halves, the
  windows not saved, the whole recording unchanged, both matrices analysed
  by the statistics. Windows of one measure (`S.measure_windows`): equal
  to the sliding-window functions at those sizes, the other measures
  unchanged, through stage 1 too; the settings checked, the warnings, the
  keys.
- `test_reference_statistics`: the group tests against `ttest2`, `fitlm`,
  PERMUTOOLS and PALM (statistic, degrees of freedom and permutation p;
  the z of each permutation on its own degrees of freedom is PALM's; the
  sign flips of `S.group_test = 'sign_flip'` against PALM's `-ise`), the
  correlations against `partialcorr` and PERMUTOOLS, the studentised slope
  of the correlations against statsmodels' HC3 t and the wild bootstrap
  against wildboottest ("Correlations: the studentised slope", below),
  Hedges' g against PERMUTOOLS, the adjusted g against `fitlm` and
  `hedges_g`, the BCa interval of g against `bootci`, the noncentral t
  interval of the coverage check against scipy, `t_to_z` against PALM's
  `palm_gtoz` (its tests of the brain
  network states are skipped here by design).

The references each test needs (a test whose reference is missing is
skipped, reported as incomplete, not failed):

| Test | Reference |
|---|---|
| `test_reference_connectivity` | Brainstorm's whole tree, able to start headless (with the `brainstorm.jar` that `tools/fetch_toolboxes.sh` fetches; its anatomy templates are not needed); FieldTrip; ROInets, the copy in var-EEG-FC (github.com/sahar-allouch/var-EEG-FC), unpacked as `Toolboxes/GitHub resources/var-EEG-FC-main/var-EEG-FC-main/+ROInets` |
| `test_reference_statistics` | PERMUTOOLS (github.com/mickcrosse/PERMUTOOLS) and PALM (github.com/andersonwinkler/PALM, commit 7c00e18), as `Toolboxes/GitHub resources/PERMUTOOLS-master` and `PALM-master` or on the path; statsmodels and wildboottest 0.3.2, in the Python virtual environment `Toolboxes/python-references` (`python3 -m venv python-references`, then `python-references/bin/pip install wildboottest==0.3.2 statsmodels`) or in `python3` (stored statsmodels 0.14.5 values are compared without Python) |
| `test_static_statistics` | the Brain Connectivity Toolbox (`Toolboxes/BCT`), for the comparison of the graph metrics only; NBS 1.2, the whole toolbox (nitrc.org/projects/nbs; `Toolboxes/NBS1.2` or on the path), for the paired NBS against `NBSglm` with `GLM.exchange` |
| `test_static_decisions` | the Bioinformatics Toolbox (`mafdr`), for the comparison of `fdr_bh` only |
| `test_anatomy` | Brainstorm's whole tree with its ICBM152 template (`brainstorm3/defaults/anatomy/ICBM152`: in Brainstorm's zip, not in its git repository, which `tools/fetch_toolboxes.sh` fetches; copy that folder from the zip of the same version; `tools/make_anatomy.m` needs it too), for `make_anatomy`; a Python with OpenMEEG's package (`pip install openmeeg numpy scipy`) named by the environment variable `OPENMEEG_PYTHON`, for the leadfield of a new cap |
| `test_tangential_gain` | a Python with OpenMEEG's package named by `OPENMEEG_PYTHON` (about a minute) |
| `test_psd` | FieldTrip and Brainstorm as fetched by `tools/fetch_toolboxes.sh` (`clusterstat`, `ft_inverse_eloreta`, Brainstorm's PSD functions) |

The suite runs on R2024b and the latest MATLAB release on Linux, Windows
and macOS (`.github/workflows/tests.yml`: the toolboxes fetched with
`tools/fetch_toolboxes.sh --static`, no Parallel Computing Toolbox, and on
Windows the Visual C++ 2010 runtime that FieldTrip's MEX files need); a
second job runs `tests/python` (the checks of the leadfield tool, with
OpenMEEG's Python package from PyPI, on Linux). On Linux the suite also
computes the leadfield of a new cap (`test_anatomy/test_leadfield_of_a_new_cap`:
21 positions of the ASA 10-05 cap given as a CSV file, through
`tools/build_leadfield_openmeeg.py`, must give the shipped cap's leadfield
at these positions; elsewhere only with the environment variable
`OPENMEEG_PYTHON` naming a Python with OpenMEEG's package: minutes and
about 7 GB of memory) and, with Brainstorm's ICBM152 template downloaded
from Brainstorm's site (not in its git copy; the step may fail without
stopping the job, the test is then skipped),
`test_anatomy/test_make_anatomy_template`. Three tests are skipped by design, since they need the brain network
states: the windowed stage 2 of `test_static_integration`, and the
duration and adjusted Rand index checks of `test_reference_statistics`.
On GitHub, a skip is not a pass: after the suite, `tools/check_test_skips`
lists every skipped test with its reason and stops the job when a reason
is not one of those it expects there (the references in the table above,
which the workflow does not install, the tests of the states, and the
checks that depend on the computer). A test that stops running because a
toolbox is no longer found, or because Brainstorm cannot start headless
on the runner, then fails the job.
Run one MATLAB release at a time on one machine: `test_static_integration`
writes to `tempdir/static_test_results`, which the run that finishes first
deletes.

## Validation

- **Stage 1.** The measures are checked against their formulas and
  against reference software ("Tests" above; Brainstorm below). The
  whole-recording matrices equal those of a run with sliding windows on
  the same recording (`test_static_estimators`, 1e-10; dwPLI included).
- **Same as Brainstorm.** `tools/compare_with_brainstorm.m` gives
  Brainstorm's connectivity process (`process_plv1n`, `bst_connectivity`,
  Hilbert transform) and `static_connectivity` the same analytic signal:
  on three recordings of the OpenNeuro example (120 s, 24 regions, alpha
  8–13 Hz) PLV, ciPLV, wPLI and PLI are equal (largest difference 1e-14).
  dwPLI has no usable Brainstorm counterpart on a continuous recording:
  Brainstorm's Hilbert dwPLI (not offered in its interface) gives 1.2 to
  2.0 on these recordings, above the largest possible value, 1, because
  its sums are averaged before the debiasing. The tool also computes this
  pipeline's dwPLI on the epochs of Brainstorm's Fourier dwPLI (1 s epochs
  as trials, Vinck et al. 2011); the dwPLI itself is validated against
  FieldTrip (`test_reference_connectivity`).
- **Simulations** (`test_static_ground_truth`,
  `simulation/run_static_simulation.m`; z statistics on the Welch df,
  max-statistic family test). 16 + 16 recordings of 60 s, DMN coupling
  0.30 against 0.45: the measured within-DMN wPLI follows each
  recording's planted coupling (r = 0.77); the group difference is found
  (g = 1.78, family-wise p = 0.0025, `p_bb` = 0.005), but not confined to
  the DMN: the salience–DMN block differs more (g = 2.29), 8 other blocks
  are significant, and the NBS component (37 edges, in the planted
  direction, none in the other) has 31% of its regions in the DMN (source
  leakage). The planted score correlates r = 0.67 with within-DMN wPLI
  (0.60 planted; p = 0.002 by the wild bootstrap) but is not significant
  after the correction over its family of 28 network blocks (family-wise
  p = 0.55): with 16 subjects the bootstrap's null differs between
  blocks, and blocks with a wider null set the maximum (the
  max-statistic stays valid but loses power). The three global graph
  metrics, which follow the same coupling, do correlate (|r| 0.62–0.68,
  family-wise p ≤ 0.008). The null dataset (equal coupling, no
  correlation): within-DMN g = 0.47 (family-wise p = 0.98), no
  significant test in the run (0 of 214), no NBS component.
- **Usability.** Twelve simulated recordings made as unlike each other as
  possible, in one folder without a BIDS layout: 19 channels with the old
  10-20 names (T3–T6), 32 with labels such as `EEG Fp1-REF`, 64 and 128
  (10-05 positions), upper-case labels; 128, 200, 250, 256, 500, 512,
  1000 and 1024 Hz; EEGLAB, EDF, BDF, BrainVision and FIF files; ECG and
  VEOG channels, a flat channel, a boundary event, a 5 s stretch of NaN,
  an EEGLAB file of 2 s epochs; a semicolon-separated subject table with
  decimal commas and IDs 001–012. Both steps with the six bands, eLORETA
  and LCMV, wPLI and orthogonalised AEC, every family and NBS (stage 1 13
  minutes, statistics 3 minutes, on R2024b): 11 recordings analysed, the
  epoched one stopped with the message explaining the 8-s minimum. With
  the individual bands and wMNE, the recordings in which restingIAF finds
  no alpha peak (10 of 12: the simulation has no posterior alpha rhythm)
  keep the fixed bands; with the Destrieux atlas (148 regions) and no
  network table, the network features are skipped.
- **Band power across regions.** The band power of a region is not
  comparable between regions: with eLORETA and the mean of the region's
  sources, small medial temporal regions (parahippocampal, entorhinal,
  temporal pole) have the largest power in real recordings and large
  frontal ones the smallest. Compare a region between recordings or
  groups.
- **Data rank** (`stage1_summary.csv`, `data_rank`): the number of
  independent signals in the channels used, after the average reference
  (as the inverse solutions see them), from the eigenvalues of their
  covariance, by MNE-Python's rule for data stored as 32-bit floats
  (`connectivity.signal_rank`: eigenvalues above 5 × 10⁻¹¹ of the largest
  for 60 channels, 2.4 × 10⁻¹⁰ for 129), so that the rounding of 32-bit
  floats does not count as one more signal. In ICA-cleaned recordings the
  gap between kept and removed eigenvalues is wide, so the limit does not
  decide the rank. Files of integers round each value to a step q (16-bit
  EDF, 24-bit BDF, BrainVision INT_16: the step is in the header; a file
  of integers converted to floats without further processing: the values
  sit on a step, which is found), a noise of variance q²/12 in every
  channel, far above that rule for 16-bit files, which fills the
  dimensions that cleaning removed; eigenvalues up to twice that variance
  are not counted either (`get_eeg_data`, `quantisation_step` in
  `stage1_summary.csv`). Eight cleaned recordings of 60 channels (rank
  24–44) saved as 16-bit EDF: rank 44–59 with MNE's rule alone, the rank
  of the float file in all eight with the step (their smallest eigenvalue
  112 to 39,000 times the limit); as 24-bit BDF: the rank of the float
  file with either rule (`test_static_estimators/test_signal_rank_of_integer_files`,
  `test_static_stage1/test_data_rank`: a recording of rank 44 saved as
  EDF has rank 44, 52 with MNE's rule alone). Channels of different steps
  (an auxiliary channel of a wider range labelled as EEG) are counted each
  against its own step (`connectivity.channel_rank`): the covariance is
  whitened by the rounding noise's covariance after the average
  reference, P diag(q²/12) P, and its eigenvalues above 2 are counted (one
  step for all: the rule above exactly). Rank 40 on 64 channels, one of
  them on a 30 times larger step: 40, as many as MATLAB's generalised
  eigenvalues `eig(A, B)` above 2; the largest step for every channel
  counts fewer
  (`test_static_estimators/test_channel_rank_of_channels_of_different_steps`). The symmetric
  orthogonalisation counts the regions' rank with MNE's rule, at most the
  data rank; LCMV's `lcmv_kappa = 'rank'` is the data rank.
- **Other head models** (`docs/anatomy.md`). Three heads made by
  `tools/make_anatomy.m` with Brainstorm 3.250107 (with its fix 952475b)
  and compared with the shipped head through their leadfields (the 343
  electrodes of the ASA 10-05 cap, the 68 Desikan-Killiany regions; for
  each region the topography of its sources' summed gain, whose overall
  sign is arbitrary: |r| between heads, and the ratio of its norms).
  - **ICBM152 from Brainstorm** (its current template; 9 minutes with the
    leadfield): the cortex, scalp, atlas and cap of the shipped head
    exactly (`test_anatomy`); its skulls have 1922 vertices instead of 642
    and are another segmentation (inner skull 2007 against 2198 cm³, skull
    4.9 against 4.1 mm, scalp 9.8 against 8.9 mm), hence a gain about 9%
    lower (sources: r median 0.999; amplitude ratio 0.91, 5–95% 0.83–1.00).
  - **Colin27_2016** (a Brainstorm template, downloaded; 1.4 minutes): the
    cap moved by 1.3 mm (median; max 6.0) onto its scalp.
  - **CAT12 on Colin27's T1** (`'t1'`: an individual head as made for a
    subject, from the template's own MRI, so that it can be set against
    the Colin27_2016 head; CAT12 12.9; 29 minutes, the caps and leadfield
    5 more): cortex = CAT12's central surface (15,002 vertices), atlases
    from CAT12 (Desikan-Killiany, Destrieux, Schaefer, HCP_MMP1, ...),
    non-linear MNI normalization, BEM of 1922 vertices per surface. Its
    scalp has two bumps on top of the head (57 vertices standing out by
    more than 8 mm, up to 39 mm; none on the other heads: at most 7 mm),
    which `make_anatomy` reports: the four electrodes on them moved by
    12 to 34 mm (FCC3h, FCC4h, FCC2, FCC1); the cap otherwise by 2.0 mm
    (median). The cap goes through the linear part of the MNI
    normalization: through CAT12's non-linear deformation (fitted to the
    brain) the electrodes would move by 3.7 mm (median), nine by more than
    10 mm.

  | Heads | Regions: \|r\| median (min) | Regions with \|r\| < 0.9 | Norm ratio median (range) |
  |---|---|---|---|
  | ICBM152 (Brainstorm) vs shipped | 0.999 (0.926) | 0 of 68 | 0.91 |
  | Colin27_2016 vs shipped | 0.924 | 33 | 0.95 |
  | CAT12 on Colin27 vs shipped | 0.910 | 32 | 0.83 |
  | CAT12 on Colin27 vs Colin27_2016 | 0.969 (0.411) | 22 | 0.87 (0.68–1.14) |
  | CAT12 on Colin27 vs ICBM152 (Brainstorm) | 0.909 | 32 | 0.92 |

  Another template changes the topographies of about half of the regions
  (|r| < 0.9) more than another segmentation of the same template does;
  CAT12 on the same MRI comes closer to that template than to the
  ICBM152, as it should. Edge-level results therefore depend on the head
  model, and a study should report which one it used.
- **Not tested here**: computing a leadfield for a new cap on Windows
  (tested on Linux on GitHub, "Tests" above, and on macOS with Apple
  silicon: about 3 minutes; the other tests pass on Linux, Windows and
  macOS).

## Statistics

These checks were made with the pipeline's own functions (`perm_ancova_maxT`,
`perm_partial_corr_maxT`, `cluster_perm_test`, `family_adjust`), in
MATLAB R2026a. The simulations behind the tables of this section are in
`tools/validation/`, one MATLAB function per table, which reproduces it
with the documented seeds and sizes (its README lists them; the first
argument of each is the number of simulations).

### Unequal groups

With one group much larger than the other and the smaller group more
variable, the groups are not exchangeable under the null, and permutation
p-values of the raw Welch t or Welch-type G are somewhat too small in the
far tail. The statistic of the data and of every permutation is therefore
turned into z on its own degrees of freedom before counting, as PALM does
(Winkler et al. 2014), which removes the excess. 8 against 30
recordings, the smaller group with 3 times the SD, no difference; 8,000
simulations, 1,999 permutations each; share of p below each level:

| Test | p < 0.05 | p < 0.01 | p < 0.005 | p < 0.001 |
|---|---|---|---|---|
| Welch t, group labels permuted, z on its df | 0.041 | 0.0070 | 0.0045 | 0.0006 |
| ANCOVA (Welch-type G, Freedman–Lane, age), z on its df | 0.044 | 0.0070 | 0.0045 | 0.0008 |
| Welch t, raw | 0.059 | 0.018 | 0.0099 | 0.0026 |
| ANCOVA, raw G | 0.062 | 0.020 | 0.011 | 0.0026 |
| Welch t, sign flips (`S.group_test = 'sign_flip'`), z on its df | 0.048 | 0.013 | 0.0085 | 0.0035 |
| ANCOVA, sign flips, z on its df | 0.048 | 0.014 | 0.0084 | 0.0027 |

The family-wise error of a few columns is 0.07 at 0.05 (10 against 25
recordings) with permutations, and Freedman–Lane permutations with
covariates are slightly liberal at strong imbalance (about 0.055 at
0.05). The check of sample sizes notes every comparison whose larger
group is at least 3 times the smaller, with the group SDs in the tables.

### Sign flips and permutations under the null

`S.group_test` sets the null of every group comparison: the feature
families, the PSD clusters and the NBS.

- `'permutation'` (the default): the residuals of the model without the
  group are permuted between the recordings (Freedman–Lane; without
  covariates, the group labels). Exact when the recordings are
  exchangeable: the two groups' values differ at most in their mean,
  whatever their shape, skewed or not. A group more variable than the
  other breaks this. The z of each draw on its own degrees of freedom
  (above) repairs one test, but not quite the maximum over a family, and
  not the NBS, whose components grow from many edges at once.
- `'sign_flip'`: the same residuals times random signs, one per
  recording and draw, the same for every column (PALM's `-ise`,
  independent and symmetric errors; Winkler et al. 2014). Valid when each
  recording's residual is symmetric around zero, whatever its variance: a
  more variable group does no harm, skewed values do. n recordings give
  2^(n − 1) distinct draws (up to their sign); stage 4 warns when these
  are fewer than `S.n_perm` (`run_statistics:sign_flip_draws`).

`perm_ancova_maxT` with sign flips agrees with PALM's `-ise`
(`test_reference_statistics`: G and df equal, p_unc and p_maxT within
Monte Carlo error, with and without a covariate, and for a column with
missing values); the NBS draws its signs the same way
(`compute_NBS_analysis`). Both nulls on the same datasets, no group
difference:

| Test (normal values) | Permutations (default) | Sign flips |
|---|---|---|
| One test, 8 + 30, the 8 with 3 × the SD: p < 0.05, < 0.01, < 0.005, < 0.001 | 0.041, 0.0070, 0.0045, 0.0006 | 0.048, 0.013, 0.0085, 0.0035 |
| The same, age as covariate | 0.044, 0.0070, 0.0045, 0.0008 | 0.048, 0.014, 0.0084, 0.0027 |
| Max-T over 5 columns, 10 + 25, the 10 with 3 × the SD: family-wise error at 0.05 | 0.072 | 0.053 |
| The same, age as covariate | 0.070 | 0.050 |

(8,000 and 2,000 datasets; "Unequal groups" above and "Where the methods
come from" below.)

The PSD cluster test (`cluster_perm_test`, FieldTrip's rules) and the
max-T over the channels, on 54 spatially correlated channels of the
default cap (FieldTrip's neighbours), 4,000 datasets per case, 1,000
draws: family-wise error at 0.05 (95% CI about ± 0.007;
`tools/validation/cluster_test_null.m`; skewed: standardised chi-square
with 4 degrees of freedom, skewness 1.41):

| Case | Clusters: permutations (default) | Clusters: sign flips | Max-T over channels: permutations | Max-T: sign flips |
|---|---|---|---|---|
| 25 + 25, normal | 0.051 | 0.052 | 0.052 | 0.052 |
| 10 + 30, the 10 with 3 × the SD, normal | 0.097 | 0.054 | 0.093 | 0.048 |
| 10 + 30, the 10 with 3 × the SD, age as covariate, normal | 0.089 | 0.051 | 0.092 | 0.045 |
| 25 + 25, skewed | 0.050 | 0.052 | 0.050 | 0.050 |
| 10 + 30, skewed | 0.050 | 0.061 | 0.047 | 0.066 |
| 10 + 30, the 10 with 1.5 × the SD, skewed | 0.065 | 0.077 | 0.086 | 0.079 |
| 10 + 30, the 10 with 3 × the SD, skewed | 0.107 | 0.090 | 0.185 | 0.099 |

Both hold 0.05 with groups of equal spread, normal or skewed, equal in
size or not, except sign flips with skewed values in unequal groups
(0.061 and 0.066). With a smaller group three times as variable,
permutations gave 0.09–0.10 and sign flips about 0.05 with normal
values; with skewed values and unequal spread both exceeded 0.05, the
max-T of permutations most (0.185).

The NBS (`compute_NBS_analysis`: primary threshold 3.1 on z, component
extent, 999 draws; 68 regions, the edges of a recording correlated), 400
datasets per case: share of datasets with a component of p_both ≤ 0.05
(Monte Carlo SE 0.011; `tools/validation/nbs_null.m`):

| Case | Permutations (default) | Sign flips |
|---|---|---|
| 20 + 20, normal | 0.037 | 0.040 |
| 20 + 20, age as covariate, normal | 0.072 | 0.065 |
| 20 + 20, A with 3 × the SD, normal | 0.077 | 0.045 |
| 10 + 30, the 10 with 3 × the SD, normal | 0.185 | 0.033 |
| 10 + 30, the 10 with 3 × the SD, age as covariate, normal | 0.152 | 0.048 |
| 20 + 20, skewed | 0.065 | 0.062 |
| 20 + 20, A with 3 × the SD, skewed | 0.223 | 0.145 |
| 10 + 30, skewed | 0.045 | 0.120 |
| 10 + 30, the 10 with 1.5 × the SD, skewed | 0.085 | 0.182 |
| 10 + 30, the 10 with 3 × the SD, skewed | 0.295 | 0.195 |

The NBS is the most sensitive to a group more variable than the other:
its components grow from many edges at once. Sign flips hold it with
normal values whatever the spread, but with skewed values they reject
too often even when the two groups are equally variable (0.120 for
10 + 30, where permutations give 0.045). With a covariate that differs
between the groups (age, 5 years more in one group, with an effect on
every edge) both were slightly above 0.05 (0.065 and 0.072).

Paired comparisons (`pair_by`; `perm_paired_maxT`): the one-sample t of
each subject's difference, its null from sign flips of the differences,
the same signs for every column. They are exact when a subject's two
recordings are exchangeable under the null (then the difference is
symmetric, whatever the shape of the values), and approximate when the
difference itself is skewed or with covariates. n subjects recorded
twice, 5 columns, no change on average, 4,000 datasets per case, 999
sign flips (with 8 subjects all 2^8 patterns): share with p_unc ≤ 0.05
in one column and family-wise error of p_maxT at 0.05 (95% CI about
± 0.007; `tools/validation/paired_null.m`):

| Case | n = 8 | n = 12 | n = 20 | n = 40 |
|---|---|---|---|---|
| normal: one test; family-wise | 0.045; 0.054 | 0.051; 0.052 | 0.051; 0.048 | 0.051; 0.056 |
| skewed values (each recording a standardised chi-square, 4 df) | 0.054; 0.050 | 0.053; 0.053 | 0.050; 0.055 | 0.046; 0.049 |
| second recording 3 × as variable | 0.050; 0.049 | 0.049; 0.050 | 0.051; 0.054 | 0.051; 0.052 |
| skewed differences (the change a standardised chi-square, mean 0) | 0.067; 0.129 | 0.071; 0.132 | 0.069; 0.112 | 0.068; 0.095 |
| a covariate that changes (its uncentred change; Freedman–Lane) | 0.052; 0.049 | 0.048; 0.047 | 0.054; 0.052 | 0.057; 0.052 |

Skewed values do no harm as long as both recordings come from the same
distribution, nor does a second recording more variable than the first.
A change that is itself skewed (a few subjects changing much, most
little, in the opposite direction) breaks the symmetry the sign flips
rest on: one test rejected at 0.07 and the family's maximum at 0.10–0.13,
decreasing with more subjects. The paired t and its sign-flip p agree
with PALM's one-sample test with `-ise`, PERMUTOOLS' `permuttest` and
FieldTrip's `depsamplesT`, and in the NBS with NBS 1.2's `GLM.exchange`
(`test_reference_statistics`, `test_static_statistics`).

Exchangeability blocks (`S.exchangeability_blocks`; permutations within
each block, a variance group per group × block, PALM's `-eb` and `-vg`):
two sites of 20 recordings, no group difference within either, 5
columns, 2,000 datasets, 999 permutations (95% CI about ± 0.01;
`tools/validation/blocks_null.m`): one test; family-wise error at 0.05:

| Case | Permutations over all recordings (1.4.0) | Site as covariate | Blocks | Blocks and site as covariate |
|---|---|---|---|---|
| 10 + 10 per site; site 2 higher by 1 SD and 2 × as variable | 0.024; 0.037 | 0.035; 0.054 | 0.037; 0.057 | 0.037; 0.053 |
| 15 A + 5 B, then 5 A + 15 B; site 2 higher by 1 SD | 0.267; 0.411 | 0.057; 0.057 | 0.047; 0.052 | 0.056; 0.054 |
| the same, site 2 also 2 × as variable | 0.147; 0.212 | 0.059; 0.053 | 0.049; 0.056 | 0.059; 0.052 |

When the groups are spread unevenly over sites that differ, a
comparison over all recordings tests the sites as much as the groups
(0.41); the site as covariate or the blocks remove it, the blocks
without assuming that the site shifts every value by the same amount,
and with each site's own variance. The blocks' G, df and p agree with
PALM's `-eb` and `-vg` (`test_reference_statistics`).

Real connectivity edges are skewed. In the whole-recording matrices of
real resting-state recordings (two groups, 60 and 78 recordings,
eLORETA, six bands), each edge's values over the recordings of a group
had a median skewness (over the edges) of 1.1 to 1.7 for wPLI and 0.4 to
1.7 for the orthogonalised AEC, by band and group, and the two groups
were about equally variable: the median ratio of their SDs was 0.87 to
1.14, its 10th and 90th percentiles within 0.68 and 1.52. The PSD
measures of the same recordings: absolute (log) power about symmetric
(median skewness −0.10 to 0.08, channels and regions), relative and
periodic power skewed (0.22 to 0.99), the groups again about equally
variable (median SD ratio 0.92 to 1.05). That is the case in which
permutations are exact and sign flips are not, hence the default. Sign
flips are the better choice when one group is clearly more variable and
the values are about symmetric.

### Correlations: the studentised slope

A permutation test of r (or partial r) tests that feature and score are
independent, not that they are uncorrelated (DiCiccio & Romano 2017):
when the spread of the feature changes with the score but r is 0, it
rejects too often. `perm_partial_corr_maxT` therefore tests, in place
of r, the slope of the feature on the score (covariates and intercept in
the model) over its HC3 standard error (MacKinnon & White 1985; Long &
Ervin 2000), then z on N − 2 − q degrees of freedom. r is still
reported, and `t_hc3` beside it. Its null distribution comes, by default
(`S.correlation_test = 'wild_bootstrap'`), from a restricted wild
bootstrap (Rademacher signs, null imposed; Davidson & Flachaire 2008;
MacKinnon 2013), which keeps the link between the score and the spread;
`'permutation'` permutes the score instead, each permutation studentised
in the same way, which breaks that link.

Rejection at p < 0.05 under the null, age and sex as covariates, 499
permutations or draws, 2,000 datasets per row:

| n | SD of the feature | studentised slope, permutations | studentised slope, wild bootstrap (default) | r, permutations (for comparison) |
|---|---|---|---|---|
| 20 | 0.2 + 2\|x\| | 0.102 | 0.057 | 0.207 |
| 40 | 0.2 + 2\|x\| | 0.084 | 0.054 | 0.238 |
| 60 | 0.2 + 2\|x\| | 0.078 | 0.055 | 0.215 |
| 120 | 0.2 + 2\|x\| | 0.051 | 0.042 | 0.235 |
| 20 | 1 + 0.5\|x\| | 0.073 | 0.057 | 0.100 |
| 40 | 1 + 0.5\|x\| | 0.065 | 0.059 | 0.120 |
| 60 | 1 + 0.5\|x\| | 0.064 | 0.052 | 0.121 |
| 120 | 1 + 0.5\|x\| | 0.048 | 0.046 | 0.107 |
| 20–120 | constant | 0.045–0.059 | 0.047–0.060 | 0.045–0.055 |

Below about 100 recordings a strongly heteroscedastic feature still
gives 6–10% at 0.05 with permutations; the wild bootstrap stays within
0.042–0.060. With a constant spread both lose a little power (a slope of
0.4 SD found in 0.30, 0.60, 0.80 and 0.98 of the datasets at n = 20, 40,
60 and 120 with permutations, 0.28, 0.58, 0.79 and 0.98 with the wild
bootstrap, 0.34, 0.64, 0.83 and 0.99 for r). Hence the wild bootstrap
is the default: it costs at most 2 points of power, and the
permutations' excess matters at the numbers of recordings usual here. A
draw and its opposite signs give the same |t|, so n recordings give
2^(n − 1) distinct draws (32 at 6, 2,048 at 12): with very few
recordings its p values are coarse, and the statistics warn when these
draws are fewer than `S.n_perm` (`run_statistics:wild_bootstrap_draws`);
permutations, exact when feature and score are independent, are then
finer. Plot the feature against the score when a correlation matters.

Checks (`tests/test_reference_statistics.m`): `t_hc3` equals statsmodels'
`OLS(...).fit(cov_type='HC3')` t (1e-10; statsmodels 0.14.5, with and
without covariates, Pearson and Spearman); the permutation statistics
equal those redone one at a time with the textbook sandwich of the full
model; the wild bootstrap's p equals that of wildboottest 0.3.2's
`WildboottestHC` (Roodman et al. 2019; Rademacher, null imposed) within
Monte Carlo error; null datasets within 0.03 of 5%.

### Effect size with covariates

With covariates the group comparison tests the adjusted difference b1.
`g` is its effect size: b1 over the pooled within-group SD of the raw
values, times Hedges' exact J on nA + nB − 2 degrees of freedom (What
Works Clearinghouse handbook, version 5.0, 2022, appendix E), with a
bias-corrected and accelerated (BCa) bootstrap CI (2,000 resamples within
each group, the model refitted on each; the acceleration from the
jackknife, each subject left out in turn, within its group:
`bca_interval`, the formulas of MATLAB's `bootci`, Efron 1987; DiCiccio &
Efron 1996; Davison & Hinkley 1997); `g_unadjusted` is the raw g with its
CI. Without covariates both are Hedges' g. Checks: `g` equals `hedges_g`
times `fitlm`'s b1 over the raw difference of the means (1e-10);
`bca_interval` equals `bootci`'s BCa interval on the same resamples
(1e-12) and, with the groups as strata, uses the exact acceleration of a
difference of means. Simulation (age as covariate, group B 5 years older
on average, age raising the feature by 0.05 SD per year, 1,000 datasets,
1,000 resamples each):

| Groups | true δ (target) | adjusted g, mean (SD) | 95% CI covers the target | CI width, mean | raw g, mean |
|---|---|---|---|---|---|
| 20 + 20 | 0.5 (0.459) | 0.464 (0.316) | 0.951 | 1.27 | 0.684 |
| 10 + 30 | 0.8 (0.734) | 0.742 (0.374) | 0.942 | 1.46 | 0.963 |
| 30 + 30 | 0 (0) | 0.006 (0.257) | 0.956 | 0.99 | 0.232 |

The raw g mixes the group difference with the age difference between the
groups; the adjusted g does not. The percentile CI that the pipeline gave
before version 1.4.0 covered 0.932, 0.923 and 0.941 on the same
resamples (`tools/validation/adjusted_g_coverage.m`).

Without covariates, three 95% intervals of Hedges' g on the same
resamples (`tools/validation/g_interval_coverage.m`; 2,000 datasets per
case, 2,000 resamples; Monte Carlo SE of a coverage 0.005); the
noncentral t interval is exact for normal values with equal variances
(`tools/validation/nct_g_interval.m`, a reference only):

| Groups | δ (target) | values | percentile | BCa (the pipeline) | noncentral t | CI width, mean: percentile, BCa, noncentral t |
|---|---|---|---|---|---|---|
| 20 + 20 | 0.5 | normal | 0.928 | 0.950 | 0.947 | 1.29, 1.28, 1.24 |
| 10 + 30 | 0.8 | normal | 0.919 | 0.940 | 0.953 | 1.47, 1.46, 1.46 |
| 30 + 30 | 0 | normal | 0.946 | 0.958 | 0.954 | 1.03, 1.03, 1.00 |
| 10 + 30 | 0.5 (0.382) | normal, the group of 10 twice as variable | 0.903 | 0.934 | 0.849 | 2.02, 2.01, 1.43 |
| 20 + 20 | 0.5 | skewed (χ² with 4 df) | 0.920 | 0.942 | 0.941 | 1.29, 1.28, 1.24 |

The percentile interval covered less than 95% in small or unequal groups
(0.90–0.93); BCa came closest to 95% in every case (0.934–0.958). The
noncentral t interval assumes equal variances: with the smaller group
twice as variable it was too narrow and covered 0.849. It also has no
form with covariates, so the pipeline gives BCa with and without them.

### Multiple testing: the max-statistic family test

A family is one feature family and one comparison or correlation set
(for one band, inverse and measure). Every test of a family runs on the
same permutations, and each enters as a |z| (a Welch t or G turned into z
on its own degrees of freedom, the t of a partial r likewise), so that
tests of different N weigh the same. The family's largest |z| is compared
with the largest of each permutation (Westfall & Young 1993): `family_p`,
the family as a whole. `p_maxT_family` is each test's step-down max-T p
(`stepdown_maxT.m`; Westfall & Young 1993; Ge et al. 2003): the strongest
test against the family's maximum in each permutation (its p is
`family_p`), each next one against the maximum over the tests not
stronger than it, the p-values kept in the order of the |z|. It controls
the family-wise error as the single-step test does (each test against the
family's maximum: the pipeline's `p_maxT_family` before 1.5.0, and
PERMUTOOLS' and PALM's correction), with p-values equal or smaller: it is
the closed testing (Marcus et al. 1976) of the max-T tests of every subset
of the family, which `test_reference_statistics` checks by enumerating the
subsets. `p_maxT`, over the channels or regions of one feature, is the
step-down over that feature's tests. The families are selected by Benjamini–Hochberg over
`family_p`, and a test of a selected family is significant when `p_bb` =
`p_maxT_family` × F / R ≤ alpha (Benjamini & Bogomolov 2014). A selected
family has at least one significant test, and both p-values reach
1 / (n_perm + 1) whatever the size of the family. `q_fdr` stays in the
tables as a description. The decision inside a family is family-wise: an
effect spread thinly over many tests, none strong, is found less often
than with FDR inside the family. The PSD's cluster tests help only inside
a family that the max-statistic selected (`docs/psd.md`): a thin spread
effect whose strongest test does not select its family is not found by
them either.

Checks: against PERMUTOOLS (Crosse et al. 2024, `permuttest2`, max
correction; 5 datasets, 19,999 permutations: family p equal within Monte
Carlo error, the tests' single-step p-values correlated r ≥ 0.9999; the
step-down `p_maxT_family` never above them, below for 93 of the 100
tests). Under the null
(1,000 simulated studies each): group comparison of 20 against 30
subjects, the smaller group twice as variable, age as covariate, 10%
missing values in one feature: family p ≤ 0.05 in 4.4% (≤ 0.01 in 1.0%);
partial correlations, N 40, 10% missing values: 4.5% (≤ 0.01 in 0.9%)
with the studentised slope (4.2% with permutations of r). The whole
adjustment over 10 null families of 5 tests: a significant test in 6.0%
of 400 runs (`tools/validation/family_maxT_checks.m`). Benjamini–Bogomolov
controls the error averaged over the selected families, under
independence of the families; the families of a run share recordings and
measures, so report F and R (`families.csv`).

### Where the methods come from

The PSD analysis and the family test are taken from published toolboxes,
called where they fit and adapted where they do not, and checked against
them:

| Step | Source | Here | Check |
|---|---|---|---|
| Welch spectra | MATLAB `pwelch` (Signal Processing Toolbox) | called on each continuous piece (`psd_welch.m`) | one piece gives `pwelch` itself (`test_psd`) |
| specparam (1/f fit, peaks) | Brainstorm's `process_fooof` (FieldTrip's `external/brainstorm`), as `ft_freqanalysis` uses it | called (`psd_specparam.m`) | synthetic spectra (`test_psd`) |
| Channel neighbours | FieldTrip `ft_prepare_neighbours` (triangulation) | called (`psd_adjacency.m`) | |
| Region neighbours | Brainstorm's vertex adjacency of the cortex (`VertConn`, `tess_vertconn`) | read (`psd_adjacency.m`) | the same pairs as the cortex triangles (`test_psd`) |
| Cluster test | FieldTrip `clusterstat` (commit 0beabe6) as `ft_statistics_montecarlo` calls it: `maxsum`, parametric threshold per column, `correcttail = 'prob'` (Maris & Oostenveld 2007) | adapted to take every permutation at once (`cluster_perm_test.m`); FieldTrip's own loop is 3.5 times slower | the same clusters, masses and p as FieldTrip's `clusterstat` on 3 maps × 3,000 permutations (`test_psd`); null below |
| Family max-statistic | PERMUTOOLS `permuttest2` max correction (Crosse et al. 2024; lines 208–221), FieldTrip `correctm = 'max'` (Westfall & Young 1993) | adapted to tests of different N, covariates and missing values on shared permutations (`permu_ttest_permu_corr_BNS.m`) | against `permuttest2` (above) |
| Step-down max-T (`p_maxT`, `p_maxT_family`) | Westfall & Young 1993; Ge et al. 2003 (the step-down maxT procedure) | `stepdown_maxT.m`, on the same permutations | equal to the closed testing of the max-T tests of every subset (Marcus et al. 1976), enumerated; its smallest p equal to the single-step p, which equals PERMUTOOLS' and PALM's (`test_reference_statistics`) |
| t to z before the maximum | PALM `palm_gtoz` (Winkler et al. 2014), as for maxima over contrasts (Alberton et al. 2020) | its formula (`t_to_z.m`) | equal to `palm_gtoz` (`test_reference_statistics`) |
| Group test statistic and its df, z per permutation | PALM's v statistic with variance groups (`fastv`, `-vg`, `-twotail`; Winkler et al. 2014) | adapted (`welch_G.m`, `perm_ancova_maxT.m`): the same statistic, df and z, on the pipeline's shared permutations | against PALM itself (below) |
| Benjamini–Hochberg | Benjamini & Hochberg 1995; MATLAB `mafdr(p, 'BHFDR', true)` | `fdr_bh.m` | equal to `mafdr` (`test_static_decisions`) |
| Selection over families | Benjamini & Bogomolov 2014 | `family_adjust.m` | by hand (`test_static_decisions`); null runs above |
| Scalp maps | FieldTrip `ft_prepare_layout`, `ft_plot_topo` | called (`psd_figures.m`) | |

The cluster test with FieldTrip's rules (cluster masses are sums of z),
under the null (spatially correlated channels on 54 positions of the
default cap, FieldTrip's neighbours, 25 + 25 recordings, 1,000
permutations, 4,000 datasets): a cluster with p ≤ 0.05 in 5.1% of the
datasets (95% CI 4.4–5.8%): calibrated (`tools/validation/cluster_test_null.m`,
which also runs unequal groups, skewed values and sign flips: "Sign flips
and permutations under the null").

The other statistics are checked against verified implementations in
`tests/test_reference_statistics.m` (Tests, above).

Like PALM, `perm_ancova_maxT` turns the statistic of the data and of
every permutation into z on its own degrees of freedom before counting,
rather than counting the raw t or G. Under the null with
unequal groups (10 against 25 recordings, the smaller group 3 times the
SD, 5 columns, 2 with missing values, 2,000 datasets, 499 permutations):

| | Family-wise error (p_maxT ≤ 0.05) | p_unc < 0.05, per column |
|---|---|---|
| raw t, no covariates | 0.114 (95% CI 0.100–0.128) | 0.054–0.069 |
| z, no covariates (the pipeline) | 0.072 (0.061–0.084) | 0.042–0.050 |
| raw G, age as covariate | 0.115 (0.101–0.129) | 0.059–0.071 |
| z, age as covariate (the pipeline) | 0.070 (0.059–0.081) | 0.045–0.054 |
| z, no covariates, sign flips (`S.group_test = 'sign_flip'`) | 0.053 (0.044–0.064) | 0.045–0.053 |
| z, age as covariate, sign flips | 0.050 (0.041–0.060) | 0.041–0.052 |

Each column's p holds its level; with permutations the family-wise error
of the max-statistic, on which `p_maxT`, `family_p` and the selection of
families rest, does not quite (0.07); sign flips hold it, for values
symmetric around their group's mean ("Sign flips and permutations under
the null"). One permutation of the subjects
is shared by every column, so the permuted columns keep the pooled
covariance of the two groups, not the covariance the smaller, more
variable group gives the real statistics: when the groups differ in
both variance and the correlation of their columns, the max-statistic
can be liberal, and more so in larger families (not simulated here).
On the same data PALM and the pipeline agree: G and df equal, p_maxT of
the strongest column 0.040 and 0.042 (20,000 permutations each). Scripts:
`tools/validation/palm_comparison.m` (PALM's folder as its second
argument) and `tools/validation/maxT_unequal_groups_null.m` (the rows
with z, both nulls; the raw rows are alternatives the pipeline does not
use).

### Permutation resolution

A permutation p is at least 1 / (n_perm + 1), and so are `family_p` and
`p_maxT_family`, whatever the size of the family. With F families of
which one has signal, Benjamini–Hochberg selects it when its `family_p` ≤
alpha / F, and its strongest test is then significant: a family is
selected alone when at most alpha (n_perm + 1) / F − 1 permutations reach
its largest statistic. So

    n_perm ≥ F / alpha − 1

at the least, and about 10 F / alpha leaves room (9 permutations); the
strongest test of a family selected alone then has `p_bb` ≥ F / (n_perm +
1). The statistics count their families before any test, at most (the
feature families of the settings times the comparisons and correlation
sets with scores: `run_statistics.m`, `family_units.m`), give these
numbers and warn when they leave fewer than 9
(`run_statistics:resolution`), so a run with too few permutations can be
stopped before its tests; at their end they give the numbers for the
families tested. The PSD statistics count theirs at their start
(`resolution_note.m`); the PSD has its own `S.psd.n_perm`. The template's
six bands and two measures, with its four feature families and the
spectral profile, give 43 families per comparison or correlation set, so
258 with six sets: 10,000 permutations allow none (the family's largest
statistic must beat every permutation), 50,000 allow 8. A study with one
comparison and a few feature families (10–20 families) is well served by
10,000 (24–49).
