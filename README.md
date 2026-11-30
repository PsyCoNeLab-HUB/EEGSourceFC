# EEGSourceFC — static EEG source connectivity and power spectra

MATLAB pipeline for resting-state EEG: it estimates the activity of
cortical regions from the scalp recordings, measures the connectivity
between every pair of regions in several frequency bands, over the whole
recording (the default) or as the mean of short windows, and compares groups (and correlates with clinical
scores) on the edges and on the networks' graph metrics.

![From EEG recordings and a head model to sources in atlas regions, the connectivity of every pair of regions in each band with its network measures, and power spectra, then group differences and correlations](docs/pipeline.svg)

| Stage | What it does | Main function |
|---|---|---|
| 1. Source connectivity | Each recording goes through eLORETA (or LCMV, wMNE) on the ICBM152 template head, giving 68 Desikan-Killiany regions (or another atlas). Each continuous piece is band-passed in six bands (delta 1–4, theta 4–7, alpha 7–13, beta1 13–20, beta2 20–30, gamma 30–45 Hz; or bands anchored on each recording's individual alpha frequency). wPLI and orthogonalised AEC of every pair of regions (also PLV, PLI, ciPLV, AEC, and the debiased wPLI, computed by FieldTrip with epochs of 6 cycles as trials) and the band power of every region are computed over the whole recording (the default), as the mean of windows, or both (`S.static_matrices`). | `run_all` |
| 2. Power spectra | Welch spectra (4 s) of every channel and region give absolute, relative and periodic (above the 1/f fit) power in eight bands, the 1/f exponent and offset, and the alpha peak frequency. These are compared between groups and correlated per channel and region, with cluster tests, and drawn as scalp and cortex maps. The power of every source point is also computed (from the channels' cross-spectra), to check how much of its sources' power each region's signal keeps and to draw descriptive maps of every source. | `run_psd_analysis` |
| 3. Statistics | The network-based statistic (NBS) on the edges of every comparison, and where the edge differences concentrate (networks against random and spin-rotated labels). Group comparisons (permutation ANCOVA) and correlations of the graph metrics (strength, clustering coefficient, characteristic path length), network blocks, regions and band power. Each family is tested by its largest statistic; the families are adjusted over the whole run, bands included. | `run_statistics` |

`run_full_pipeline` runs the three stages in order. EEGSourceFC is the
static mode of [EEGSourceStates](https://github.com/PsyCoNeLab-HUB/EEGSourceStates),
the same pipeline with brain network states, packaged on its own.

**Contents:** 1 What you need · 2 Installation · 3 Try it · 4 Your study,
step by step · 5 Settings · 6 Outputs · 7 Limits · 8 Tests and validation ·
9 Reproducibility · More detail · How to cite · Licence

## 1. What you need

**Data**

- **EEG recordings, cleaned** (artefacts removed, bad channels removed or
  interpolated; the pipeline does not clean data), in any format
  FieldTrip reads: EEGLAB `.set`, EDF, BDF, BrainVision, FIF, ...
  Continuous recordings, with rejected stretches marked by boundary
  events, are best. Epoched files work only with epochs of at least 8 s,
  9.6 s for delta and theta (each epoch is filtered separately; a band in
  which a recording keeps no piece is left out for that recording).
- **Channel positions: usually nothing to provide.** Standard 10-20,
  10-10 and 10-05 labels (also T3–T6, `EEG Fp1-REF`, any case) are placed
  at their template positions. Only a cap with other labels (e.g. EGI's
  E1…E128) needs a channel file (positions on the template head) and, once,
  OpenMEEG to compute its leadfield (**Step 1**).
- **A subject table** (.csv, .tsv or .xlsx): one row per recording, with
  the ID (as in the file names), the group, the covariates (age, sex, ...)
  and any scores to correlate. Without one, the table is built from the
  file names (`S.id_fields`; the groups from the start of the IDs).

**Software**

- MATLAB R2024b or later with the Signal Processing and the Statistics and
  Machine Learning toolboxes; Parallel Computing is optional (recordings
  then run in parallel, with the same results). Tested on macOS (Apple
  silicon) with R2026a, and by the GitHub workflow
  (`.github/workflows/tests.yml`) on Linux, Windows and macOS with R2024b,
  the oldest release supported, and the latest; a test skipped there for
  an unexpected reason fails the workflow (`docs/validation.md`).
- The Optimization Toolbox is optional: with it, specparam (the PSD
  analysis and the spectral profile of the statistics) fits its peaks with
  `fmincon`, without it with `fminsearch`; the fits differ, and the
  optimiser is part of the cache key (installing or removing the toolbox
  recomputes the fits).
- On Windows, FieldTrip's compiled (MEX) files need Microsoft's Visual
  C++ 2010 Redistributable (x64); `setup_toolboxes` stops with this
  remedy when it is missing.
- On Windows a path holds at most 259 characters. The outputs lie up to
  about 180 characters below `S.results` (figures named after long
  correlation sets and features): keep `S.results` short (for example
  `C:\eeg`).
- Three toolboxes (versions tested):

| Toolbox | Used for |
|---|---|
| [FieldTrip](https://www.fieldtriptoolbox.org) (commit 0beabe6, April 2023) | reading the files, eLORETA, LCMV |
| [Brainstorm 3](https://neuroimage.usc.edu/brainstorm) (3.250107, commit 69bbf53) | band-pass filters, region values (only `toolbox/math` and `toolbox/core` are used; the whole folder for another head model) |
| [restingIAF](https://github.com/corcorana/restingIAF) (commit b25db38) | individual alpha frequency (spectral profile, individual bands) |
| *included:* [NBS](https://www.nitrc.org/projects/nbs) 1.2 (`3- Analysis/fun/NBS`, unchanged) | network-based statistic |

  The graph metrics follow the definitions of the
  [Brain Connectivity Toolbox](https://sites.google.com/site/bctnet/) but
  do not need it.
- Only for a cap with non-standard labels: [OpenMEEG](https://openmeeg.github.io), as command-line
  programs or as the Python package (`pip install openmeeg scipy numpy`,
  then `S.openmeeg_python` = that Python).
- Only for another head model (`tools/make_anatomy.m`): OpenMEEG (above),
  Brainstorm's whole folder with its fix 952475b (`tools/fetch_toolboxes.sh`
  applies it) and, for T1 MRIs, [SPM12](https://www.fil.ion.ucl.ac.uk/spm/) and
  [CAT12](https://neuro-jena.github.io/cat/), which Brainstorm installs
  as its plugins the first time (`docs/anatomy.md`).

## 2. Installation

1. **Folders.** Get this folder
   (`git clone https://github.com/PsyCoNeLab-HUB/EEGSourceFC`) and put it
   and the toolboxes side by side:
   ```
   <project>/EEGSourceFC/    this folder
   <project>/Toolboxes/      fieldtrip-toolbox, brainstorm3, restingIAF
   <project>/Datasets/       your recordings and subject table (or anywhere: S.data, S.subs_info)
   ```
2. **Toolboxes.** From this folder, in a terminal (bash and git; on
   Windows, Git Bash):
   ```bash
   bash tools/fetch_toolboxes.sh --static
   ```
   It downloads the three toolboxes at the tested versions into
   `../Toolboxes` (FieldTrip is about 400 MB: up to half an hour). Copies
   you already have can be used instead: on the MATLAB path, or in
   `S.toolbox_paths` (fields `fieldtrip`, `brainstorm`, `restingiaf`: each
   toolbox's root folder, e.g. `S.toolbox_paths.brainstorm =
   '/apps/brainstorm3'`). Brainstorm's whole folder must not be on the
   MATLAB path while the pipeline runs (Brainstorm started in that
   session, or its folders in the saved path): its own `process_fooof`
   would replace FieldTrip's copy, which the spectral fits use, and every
   fit would fail. `setup_toolboxes` stops when it finds it, with the
   remedy. The pipeline adds the two Brainstorm folders it uses itself.
3. **Check.** In MATLAB, from this folder:
   ```matlab
   addpath(pwd);  S = setup_toolboxes(pipeline_settings());
   ```
   It puts the code and the toolboxes on the path, stops with the list of
   what is missing, and warns when a toolbox differs from the tested
   version, for FieldTrip and Brainstorm anywhere in the folders the
   pipeline uses (`S.toolbox_check`: `'warn'`, `'error'` or `'off'`).

## 3. Try it

```matlab
run_static_demo                                % 16 + 16 simulated recordings, both steps, 5–10 minutes
results = runtests('tests');  table(results)   % the tests: 10–25 minutes, no data needed
```

`run_static_demo` simulates recordings in which the default mode network
(DMN) regions share a lagged alpha rhythm, more strongly in one group,
with a score correlated with that coupling; runs both steps on the files
over the whole recording (`S.static_matrices = {'full'}`, the default: the
mean of 0.6 s alpha windows does not find this weak and stable coupling, `docs/methods.md`, "Whole recording or windows"); and writes
what was recovered to
`simulated/static_demo/results/recovery_report.md`. In one run
(4.7 minutes): the measured within-DMN wPLI followed each recording's
planted coupling (r = 0.90), the groups differed in it (g = 2.17,
`p_bb` = 0.0005 after the adjustment over families), and NBS found one
component in the planted direction (109 edges); 14 other network blocks
differed too (source leakage, **Limits**). The planted score correlation
(r = 0.60) was not found in the 16 recordings that have the score
(measured r = 0.36).

## 4. Your study, step by step

**Step 1 — Recordings.** Put the cleaned files in one folder (subfolders
are fine, e.g. a BIDS `sub-*/eeg/`). What is accepted:

| | |
|---|---|
| Files | EEGLAB, EDF, BDF, BrainVision (tested), FIF (read in the usability run of `docs/validation.md`, not in the tests), EGI `.mff` folders (not tested); continuous or epoched; converted to µV. One recording per subject ID (BIDS sessions: an ID pattern with the session). Events of bad data (`S.bad_events`, MNE's `BAD_` annotations) are removed; boundary events (EEGLAB `boundary`, BrainVision `New Segment`) and stretches of NaN cut a recording into pieces, filtered separately; a piece that keeps less than 6 s after removing its edges (1 s, or the filter's transient: 1.8 s in delta and theta) is dropped, so pieces under 8 s (9.6 s in delta and theta); a band in which a recording keeps no piece is left out for that recording (`bands_skipped`). EDF+D and BDF+D files (gaps between their data records) stop the run: export them as continuous data with each gap marked by a boundary event |
| Channels | matched by label (case, `EEG ` prefixes, `-REF` suffixes and T3/T4/T5/T6 = T7/T8/P7/P8 handled); EOG, ECG and other channels left out; recordings may miss different channels; flat channels left out; 16 at least (fewer than 32: a warning). On a cap with other names (an ANT equidistant or EGI cap) the channel sets given by 10-20 names (posterior for the IAF, frontal, frontopolar, temporal) take the electrodes nearest to their positions (`cap_channels.m`) |
| Caps | `'ASA_10-05_343'` (any 10-20/10-10/10-05 labels; the default), `'EEGLAB_61'` (a 61-channel ANT Waveguard cap: EEGLAB channel file; positions corrected: `docs/anatomy.md`), or a file: a Brainstorm `channel_*.mat` or a CSV `label,x,y,z` in metres on the ICBM152 head, whose leadfield is computed once (OpenMEEG, through FieldTrip or OpenMEEG's Python package; either way, positions that do not fit the head (mm or cm, off the scalp, a rotated cap) and a leadfield of the wrong sign or place stop the run before it is used, also for caps without 10-20 labels) and kept with the results, named by the cap's content (with wMNE also in three orientations, for its depth weights; a three-orientation file that is not the same forward model as the normal one stops). A recording whose labels are mostly of another system (BioSemi A1–H32, EGI E1…, numbers) stops with `'ASA_10-05_343'` rather than place its few 10-20 namesakes there, in stage 1, the PSD step and the spectral profile alike: give its own channel file |
| Head model | the ICBM152 template (default), another template (Colin27, ...) or one head per subject from T1 MRIs (CAT12): folders made by `tools/make_anatomy.m` with Brainstorm's processes, `S.anatomy` (`docs/anatomy.md`). The cortex normals are taken as directions: normals not of unit length are normalised, with a warning, for the inverse and for the regions' sign flip |
| Atlases | `'Desikan_Killiany_68'` (default), a Brainstorm scout file on the ICBM152 `tess_cortex_pial_low` surface, or an atlas of the cortex by name (`'Destrieux'`, `'DKT'`, `'Schaefer_100_17net'`, ...: 22 on the ICBM152). The network features need a region table like `3- Analysis/DK68_networks.csv` (`S.network_table`); without one they are skipped |
| Rates, lengths | any; `S.core_start` and `S.core_duration` set the stretch of each file analysed; bad segments, flat or missing stretches and the trimmed edges of pieces are then removed from it, so the seconds analysed still differ between recordings (`analysed_s` in `stage1_summary.csv`): compare them between groups |

**Step 2 — Subject table.** One row per recording, any column names:

```
participant_id,group,age,sex,PANSS_pos
sub-01,control,24,f,n/a
sub-02,patient,27,m,18
```

Any delimiter, decimal point or comma; `n/a` or empty = missing; IDs are
read as text (`001` stays `001`, except in an .xlsx cell that holds the
number 1 formatted as 001: type such IDs as text). An ID that matches no
recording exactly is matched ignoring case, then leading zeros, then
separators at the end (`sub-001_`), when that is unambiguous (the matches
are printed). Numeric codes of a categorical
covariate (site 1/2/3) must be listed in `S.categorical_covariates`, or
they enter as one linear covariate.

- Two recordings per subject (sessions, eyes open and closed): one row
  per recording, a column naming the subject and one naming the
  condition. A comparison with `pair_by` (the subject column) compares
  each subject's two recordings (below); a group comparison of such a
  table would count each subject twice (the table check warns when
  another comparison pairs the recordings by that column).
- One row per subject instead: `S.table_id_field` names the token of
  `S.id_fields` that holds the subject (each recording takes its
  subject's row), and `S.wide_by = 'time'` turns columns such as
  `MADRS T0` and `MADRS T1` into a column `MADRS` holding each
  recording's own value. Each run of the statistics and of the PSD
  analysis writes the table it used, one row per recording, to its
  folder (`subject_table_used.csv`; its fingerprint in the log and the
  provenance). Complete settings for
  one recording per subject (two groups compared) or two (one group,
  paired; or two groups, their changes compared), with one row per
  recording or per subject: [docs/subject_tables.md](docs/subject_tables.md),
  and as settings files in `examples/` (one per design).
- No table (`S.subs_info = ''`): `S.id_fields`, a regular expression
  with named tokens, reads the columns from the file names, e.g.
  `'(?<subject>sub-\d+)_ses-(?<time>\d)'` gives the columns `subject` and
  `time`. The groups come from the start of the IDs (or from a token
  named `S.group_column`); `S.groups = {}` puts every recording in one
  group. With a table, `S.id_fields` adds the columns it lacks.
- Sites or datasets with their own level and spread:
  `S.exchangeability_blocks` names their column. The group comparisons
  then permute the recordings within each block only, and each group in
  each block has its own variance (PALM's `-eb` and `-vg`). G then has
  PALM's degrees of freedom, fewer than without blocks (about 15 for two
  groups in two blocks of 35 recordings each, about 138 without), so
  each edge's z is lower and fewer edges pass the NBS threshold.

Paired and group × change comparisons:

```matlab
S.comparisons = struct('name', {'T1 - T0', 'patient - control'}, ...
    'A', {{'time', '==', 'T1'}, {'group', '==', 'patient'}}, ...
    'B', {{'time', '==', 'T0'}, {'group', '==', 'control'}}, ...
    'pair_by', {'subject', 'subject'}, ...                          % the subject column
    'change', {{}, {{'time', '==', 'T1'}, {'time', '==', 'T0'}}}, ...
    'covariates', {{}, {}});
```

- **Paired** (`pair_by`, no `change`): A − B within each subject. The
  differences are tested by sign flips (the one-sample t of the
  differences; every sign pattern when there are few subjects: exact).
  Effect sizes: `g` = g_av (the mean difference over the root mean square
  of the two conditions' SDs, Hedges-corrected, as the between-group g),
  and `d_z` (over the SD of the differences). `S.covariates` do not
  apply; the comparison's own `covariates` do (none by default). A
  covariate that changes between the two recordings enters as its
  change, not centred: `diff` is then the change at no change of the
  covariate, tested by Freedman–Lane sign flips (approximate). Subjects
  with one recording only are left out, and named. With 5 pairs or
  fewer no p can be below 0.05 (warned).
- **Group × change** (`pair_by` and `change`): each subject's change from
  the second condition to the first, compared between the subjects of A
  and of B as any group comparison (Welch-type G, `S.covariates`).
- The NBS, the PSD clusters, the group matrices and the figures follow
  the same units (pairs, or changes); the duration check compares each
  subject's two recordings (signed rank), or the changes.

**Step 3 — Settings.** `pipeline_settings.m` is the template: every field
has a working default; the fields marked EDIT describe a study. Write a
small function that starts from it and changes what differs, e.g.
`settings_mystudy.m`, saved in a folder of your own on the MATLAB path
(kept apart from the pipeline, so that an update replaces the pipeline's
folder without it; the code fingerprint that the statistics record counts
only the pipeline's own files):

```matlab
function S = settings_mystudy()
S = pipeline_settings();
S.data          = '/data/mystudy/derivatives/cleaned';   % the recordings
S.file_pattern  = {'sub-*/eeg/*_eeg.set'};                % which files (may name subfolders)
S.id_regexp     = '^(sub-[^_]+)';                         % file name -> subject ID
S.core_duration = 180;                                    % seconds analysed per recording
S.montages      = {'ASA_10-05_343'};                      % standard labels
S.subs_info     = '/data/mystudy/participants.tsv';
S.id_column     = 'participant_id';
S.group_column  = 'group';
S.groups        = {'control', 'patient'};
S.comparisons   = struct('name', 'patient - control', ...
                         'A', {{'group', '==', 'patient'}}, 'B', {{'group', '==', 'control'}});
S.covariates    = {'age', 'sex'};                         % text columns become indicators
S.correlations  = struct('name', 'Symptoms', 'columns', '^PANSS_', ...
    'subjects', {{'group', '==', 'patient'}}, 'covariates', {{'age'}}, 'zero_as_missing', false);
end
```

A misspelled field stops the run and names the closest known one; a
step called without settings uses `pipeline_settings()` (a variable `S`
left in the workspace is never used). Two complete examples:
`examples/settings_bids.m` (a BIDS dataset with a standard cap) and
`examples/settings_openneuro.m` (the public OpenNeuro datasets ds003944
and ds003947, doi:10.18112/openneuro.ds003944.v1.0.0 and
doi:10.18112/openneuro.ds003947.v1.0.0, cleaned by the user beforehand:
two folders, two caps, two comparisons, correlations with symptoms and
cognition).

One example per design of the subject table, to copy and edit
([docs/subject_tables.md](docs/subject_tables.md) explains each
setting):

| File in `examples/` | Design | Subject table |
|---|---|---|
| `settings_bids.m` | one recording per subject (a BIDS dataset), two groups compared | one row per subject |
| `settings_one_row_per_recording_paired.m` | one group recorded at T0 and T1, paired: T1 − T0 | one row per recording |
| `settings_one_row_per_subject_paired.m` | one group recorded at T0 and T1, paired: T1 − T0 | one row per subject |
| `settings_no_subject_table.m` | one group recorded at T0 and T1, paired: T1 − T0 | none (from the file names) |
| `settings_group_by_change.m` | two groups recorded at T0 and T1, their changes compared (group × change) | one row per subject |

**Step 4 — Run.**

```matlab
addpath(pwd);  run_full_pipeline(settings_mystudy());
```

1. It checks the settings and toolboxes.
2. It reads the subject table and lists the recordings without a row, the
   rows without a recording, and the sample size of each comparison
   (`check_subject_table`).
3. It runs stages 1, 2 (the power spectra) and 3 in order.

Results that are already up to date are reused, so after an interruption
the same command redoes only what is missing. Up to date means made by
the same code and settings from the same files (the content of every
input file is hashed, the leadfield and the specparam optimiser
included; not the sidecars and copies next to a recording that no reader
reads: `.json`, `.tsv`, `.bak`, `.orig`, `.old`, `.tmp`, `~`; BIDS sidecars
are not read: the rate, labels, units and events are the file's own), with every output asked for (the region time series of
`S.save_scouts` too); outputs of an earlier version of the code are
recomputed. A recording recomputed without `S.save_scouts` keeps the
region time series of an earlier run that belong to its new outputs,
without writing to them (they keep the record of the code that made
them), and removes the others. Outputs made with other settings are never replaced
silently: stage 1 stops (other matrices need their own `S.results`), and
the power spectra and the statistics stop (`S.analysis_name` writes a
variant next to them; `S.replace_outputs = true` replaces them). An error
stops the run and says how to resume:
- `run_full_pipeline(S, 'from', 3)` restarts at the statistics;
- `'to', 1` stops after stage 1;
- `'from', 2, 'to', 2` runs only the power spectra
  (`S.psd.run = false` leaves them out; `'1b'`, their number until 1.2.0,
  is taken as 2, with a warning).

The statistics do not start without a recording with stage 1 outputs. At
the end it prints the time of each stage, the recordings that failed in
stage 1 (left out of the statistics), and the files to check (step 5).

Some steps print little while they work. The PSD analysis prints a line
as each part of its figures is drawn, and one per map of every source
(`[3/22] vertex_absolute_eloreta_r_<set>_<scale>.png (40 s)`). These 3-D
figures take much longer on a computer without a graphics card
(`rendererinfo` says whether MATLAB draws in software). MATLAB's own
message "IdleTimeout has been reached. Parallel pool ... is shutting
down" only closes workers that were unused for 30 minutes. The run goes
on, and a later step starts the pool again.

Stage 1 takes longer with more recordings, bands and measures, the PSD
analysis and the statistics with more permutations and families; with
`S.parallel` (the default) the recordings run on up to `S.max_workers`
workers. Each worker held up to about 6.3 GB (resident memory, measured
with 60 channels, 300 s at 1000 Hz, 15,002 sources, 68 regions and six
bands, in stage 1), so `S.max_workers` × 6.3 GB, plus the MATLAB client
(up to about 4 GB), should fit in the free memory (about 13 workers on
96 GB); stage 1 starts no more workers than the free memory holds at
about 5.5 GB each, and says so. The windows of a recording (window mean
only) take windows × regions² × 8 bytes per measure while computed (fine
atlases on long recordings: 360 regions over an hour need about 7 GB for
the 6 s AEC windows alone); stage 1 warns (`connectivity:memory`) when
they exceed half the free memory. The statistics keep every test's
statistic in each permutation for the step-down max-T of its family: 8
bytes × permutations × the family's tests, e.g. about 0.3 GB for 50,000
permutations × 68 regions × 12 scores (a correlation set of the PSD
analysis), about 2 GB at 400 regions.

Each stage can also be run on its own, so that its outputs can be checked
before the next one: `S = setup_toolboxes(settings_mystudy());` then
`run_all(S)`, `run_psd_analysis(S)` and `run_statistics(S)`.

**Step 5 — Check, then read the results.**

*Stage 1.* Open `results/Connectivity/stage1_summary.csv`. It has one row
per recording, with:
- the status (a recording that failed is listed with the reason and left
  out of the statistics);
- the seconds analysed and the pieces;
- the channels used, missing and flat;
- the noisiest channel's SD ratio (above 10: check the cleaning);
- `data_rank`: the number of independent signals left after cleaning
  and the average reference (each removed ICA component or interpolated
  channel lowers it; the rounding of data saved as 32-bit floats is not
  counted, nor that of files of integers; below
  `S.min_channels` a warning; `run_all` prints its range);
- `quantisation_step`: for files of integers (EDF, BDF, BrainVision
  INT_16, or such a file converted to floats without further processing),
  the step of their values in µV (the largest of the channels; the log
  gives the range when they differ); its rounding is a noise in every
  channel, which would otherwise count as signal in a recording cleaned
  and then saved as EDF; each channel's rounding is measured against its
  own step;
- the head model (`anatomy`);
- `eloreta_iterations`, `eloreta_reldef`: eLORETA's iterations and the
  last relative change of its weights (about 3e-6 after FieldTrip's 21
  iterations on the shipped caps; above 1e-4: not converged, with a
  warning; check the leadfield or `S.eloreta_lambda`).

*Stage 2 (power spectra).* In `results/PSD/<S.run_name>/`:
1. `recordings.csv`: every recording should be `ok`, with a specparam fit
   R² above about 0.9 (`fit_r2_low_<level>`: the share of its fits below
   0.9, which are tested all the same unless `S.psd.min_r2` leaves them
   out, `fit_excluded_<level>`); `hf_temporal`, the muscle index (a
   warning when the groups differ in it: beta power and the exponent may
   then be muscle); `used_share`, the share of the
   analysed seconds inside the Welch segments (pieces shorter than
   `S.psd.segment` are not used; a warning below half); the log names channels missing in some recordings
   (left out); `line_hz` and `line_ratio` name a narrow line (mains or
   equipment) in the mean sensor spectrum, flagged from a ratio of 2 with
   a warning (`docs/psd.md`, "Line noise"); `near_fit_start` names the
   bands whose periodic power starts less than 2 Hz above the start of the
   specparam fit, where it depends on that start: repeat a periodic result
   of such a band with a later fit start (a warning, `docs/psd.md`,
   "Reading the measures").
2. `Statistical analysis/summary.csv` and `clusters.csv`. Absolute
   regional power and the 1/f offset share one scale only when every
   recording has the same inverse operator (one head, the same channels,
   eLORETA or wMNE): otherwise a warning (`psd:absolute_scale`), and
   relative and periodic power, the exponent and the alpha frequency are
   the measures to read.
3. `figures/`: scalp maps of the channels; cortex maps of the regions in
   six views, and as 3-D `.fig` files to turn with the mouse in MATLAB
   (and in `figures/within_family/`, what is significant within its
   family only: exploratory, see below).
4. `region_power_check.csv`: how much of its sources' power each region's
   signal keeps (the sign-flipped mean of the sources cancels sources of
   opposite phase); `region_point_spread.csv`: how much of each region's
   signal comes from its own sources (leakage from the rest of the
   cortex, cancellation inside the region); the maps of every source's
   power (`vertex_*.png`) are descriptive, not tested.

The spectra are kept, so a change of band or test recomputes nothing.
Details: `docs/psd.md`.

*Stage 3.* In `results/Statistics/<S.run_name>/` (`main` by default; a
variant of the statistics on the same matrices, e.g. other covariates,
goes next to it with `S.analysis_name`: `Statistics/<run>_<name>/`):
1. The start of the log (`Statistical analysis/analysis_log.txt`): the
   recordings in each comparison and correlation set (those of stage 1,
   made or reused, in the subject table); a warning names any that cannot
   be tested (a comparison needs at least 2 per group and the covariates
   + 4 in all, a correlation the covariates + 4); the number of families,
   at most, and whether the permutations are enough for them (a warning
   when not). If the run ended "Done
   with errors", `Statistical analysis/failures.csv` lists the steps that
   failed (a family, the NBS, a figure; the PSD analysis has its own, in
   `results/PSD/<S.run_name>/`); the others ran, and the adjustment over
   families covers only the families that ran. When only figures failed,
   the run ends "every result written, but N figure step(s) failed"
   instead: no table or test is missing. `S.stop_on_error = true` stops
   at the first failure instead, a figure's too. Each run of the
   statistics (and of the PSD analysis) starts from empty output folders,
   so every table, figure and log there is from that run.
2. `Statistical analysis/summary.csv`: tests and significant results per
   band, measure and family (`status` "failed" for a family that
   failed). `families.csv`: the families selected by the
   adjustment over families (`family_selected`), with `family_p_mc_low`,
   `family_p_mc_high`, the 95% interval of each `family_p` from the
   number of permutations (a family whose interval holds `S.alpha` ×
   selected / families may be selected or not with another seed: more
   permutations settle it).
3. The tables in `Statistical analysis/<inverse>_<band>_<measure>/`:
   `static_GT_full_group_comparison.csv` (strength, clustering,
   path length), `static_networks_full_*`,
   `static_regions_full_*`, `static_power_*` (with
   `S.static_matrices = {'window_mean'}`: `window_mean` instead of `full`). A family is one band, measure and feature family with
   one comparison or correlation set. In each table:
   - `p_maxT_family` is the test's family-wise p over its family
     (step-down max-T: the strongest test against the family's largest
     statistic in each permutation, each next one against the largest of
     the tests not stronger than it);
   - `family_p` tests the family as a whole; the families of the run are
     selected on it (Benjamini–Hochberg: `family_selected`);
   - `p_bb` = `p_maxT_family` × families / families selected
     (Benjamini–Bogomolov), and `significant` = 1 when `p_bb` ≤ `S.alpha`;
   - `q_fdr`, the FDR q within the family, describes; it decides nothing.
   The figures in `figures/` are those of the significant tests. With
   `S.figures_within_family` (the default), those of the tests significant
   within their family only (`p_maxT_family` ≤ `S.alpha`, `significant` 0)
   are in `figures/within_family/`, with a `README.txt`: when no family
   has an effect, about `S.alpha` × families reach that by chance, so read
   them as leads, not results.
   Read the effect size `g` (Hedges') and its CI (bias-corrected and
   accelerated bootstrap) with every p, and each
   group's mean and SD (`mean_A`, `sd_A`, `mean_B`, `sd_B`). With
   covariates, `diff` is the adjusted difference and `g` its effect size
   (over the pooled SD of the raw values); `g_unadjusted` is the raw
   values' g. In a paired comparison `N_A` and `N_B` both count its
   pairs, `g` is g_av and the column `d_z` is added (empty for the other
   comparisons); in a group × change comparison the means are those of
   the changes. A correlation is tested with the slope over its HC3 standard
   error (`t_hc3`), more robust than r to a spread that changes with the
   score, and by default a restricted wild bootstrap (`S.correlation_test
   = 'wild_bootstrap'`), which stays near `S.alpha` from 20 recordings when
   that spread changes; permutations (`'permutation'`) can then reject too
   often below about 100 recordings (`docs/validation.md`; the statistics
   warn about extreme scores, `run_statistics:leverage`). With very few
   recordings the wild bootstrap's p values are coarse (2^(n − 1) distinct
   draws; warned, `run_statistics:wild_bootstrap_draws`); `r` is the
   (partial) correlation.
4. In `NBS/<inverse>_<band>_<measure>/`: `NBS_full.csv` (each
   component, with `p_both`, the p to compare with alpha, since both
   directions are tested, and `q_run`, Benjamini–Hochberg over the
   components of every NBS of the run, also in `NBS/components.csv`;
   exploratory; a file without components gets the column too, and one
   with components but no `p_both` is left out with a warning),
   `enrichment_full.csv`, the figures.
5. `static_reliability.csv` (`static_reliability_window_mean.csv` for
   the window mean): features with a split-half `r_sb` below about
   0.5 are measured too noisily for a group difference to be trusted.
   The window mean's halves are each measure's windows in blocks of at
   least 3 of its windows; a reliability needs both halves in at least
   half of the recordings, and the log names how many have them and why
   the others do not.

## 5. Settings (main fields of `pipeline_settings.m`)

| Field | Default | Meaning |
|---|---|---|
| `S.data`, `S.file_pattern`, `S.id_regexp` | `../Datasets`, `*.set`, `*.edf`, `*.bdf`, `*.vhdr` | the recordings and how the subject ID is read from a file name |
| `S.srate`, `S.resample` | `[]`, `[]` | expected rate (checked), resampling |
| `S.core_start`, `S.core_duration` | 0, `[]` | the analysed stretch (s); `[]` = whole recording. A continuous file is read from that stretch only, with 1 s more on each side, so a long file is not held whole in memory |
| `S.montages`, `S.atlases`, `S.inv` | `ASA_10-05_343`, `Desikan_Killiany_68`, `eloreta` | cap, atlas, inverse method(s) (`eloreta`, `lcmv`, `wmne`); the statistics analyse the first cap and atlas |
| `S.eloreta_lambda`, `S.lcmv_lambda`, `S.wmne` | 0.05, `'5%'`, SNR 3 | regularisation (eLORETA's is relative; a lower wMNE SNR regularises more); give each value its own `S.results` |
| `S.lcmv_kappa` | `[]` | LCMV only: `[]` inverts the regularised covariance as FieldTrip does (every component above its tolerance); `'rank'` keeps only the components within the data rank, as MNE-Python's beamformers (for data with fewer independent signals than channels: ICA-cleaned or interpolated); or a number of components. With fixed orientations (the default) it changes only each source's scale, so the connectivity hardly changes (region matrices with and without `'rank'`: r ≥ 0.9998 in a test); it matters with free orientations |
| `S.scout_function` | `'mean'` | each region's signal from its sources, Brainstorm's scout functions: `'mean'` (sign-flipped), `'pca'` (first principal component); also `'max'`, `'power'`, `'rms'` (not linear; power and RMS have no phase: `docs/methods.md`) |
| `S.anatomy`, `S.anatomy_individual`, `S.anatomy_fallback` | `''` (the shipped ICBM152), `false`, `false` | another head for every recording (a folder), or one folder per subject ID; subjects without one stop the run unless the fallback lets them use the ICBM152 (`docs/anatomy.md`) |
| `S.bands` | delta 1–4, theta 4–7, alpha 7–13, beta1 13–20, beta2 20–30, gamma 30–45 Hz | any number of bands |
| `S.individual_bands` | `false` | `true`: band edges anchored on each recording's individual alpha frequency (IAF ± 2 Hz for alpha; `S.bands_individual`, `S.iaf`), with the windows and filter of the band at IAF 10 Hz in every recording (`docs/individual_alpha_frequency.md`) |
| `S.conn` | `wpli`, `aec_orth` | measures: `plv`, `wpli`, `pli`, `ciplv`, `dwpli`, `aec`, `aec_orth`, `aec_symorth`, `plv_symorth` |
| `S.dwpli_epoch_cycles`, `S.dwpli_epoch_length` | 6 cycles, none | the epochs (trials) of the debiased wPLI (`dwpli`, computed by FieldTrip), in cycles of the band centre or in seconds; an estimate needs at least 10 epochs, so its windows are 60 cycles of the band centre every 30 cycles (10 epochs; `S.measure_windows.dwpli`; `docs/methods.md`) |
| `S.static_matrices` | `{'full'}` | how each measure is estimated: `'full'`, over the whole recording (`{}` = the same); `'window_mean'`, in windows then averaged; or both, each analysed on its own. Short windows bias phase measures upwards, the more so where the rhythm is stronger, and their window mean follows band power more than coupling (`docs/methods.md`, "Whole recording or windows"); `run_statistics` warns once per run when the window mean of wPLI, ciPLV, PLV or PLI is analysed, and band power from stage 2 can then be a covariate |
| `S.window_cycles` or `S.window_length`, `S.window_overlap`; `S.aec_window`, `S.aec_step` | 6 cycles of the band centre (alpha 0.6 s), `[]`, 0.5; 6 s, 0.5 s | the windows of the window mean (unused without it): phase measures in windows of a number of cycles of each band's centre or of a fixed length in seconds for every band, overlapping by the given fraction; AEC measures in windows of 6 s every 0.5 s (O'Neill et al. 2017) |
| `S.measure_windows` | none | windows of one measure instead of the common ones, e.g. `struct('wpli', struct('window_length', 2), 'aec_orth', struct('aec_window', 10, 'aec_step', 1))` (phase measures: `window_cycles`, `window_length`, `window_overlap`; AEC: `aec_window`, `aec_step`). Several window settings for one measure: separate runs, each with its own `S.results` |
| `S.aec_orth_regression` | `'recording'` | the leakage regression of aec_orth's windows (window mean only): over the recording, or `'window'` (each window's own, as ROInets' orthogonalisation of the window; leaves less leakage in the windows when the seed signal holds noise) |
| `S.filter_transition`, `S.edge_trim`, `S.min_segment` | `'brainstorm'`, 1, 6 | band-pass width (`docs/methods.md`), seconds dropped at each edge of a piece, shortest piece kept (6 s: the 6 s AEC windows of the window mean, when asked for, fit in every piece, so the whole-recording matrices and the window mean use the same data; 4 keeps more of a recording cut into short pieces with `'full'` only) |
| `S.subs_info`, `S.id_column`, `S.group_column`, `S.groups` | `participants.tsv`, `participant_id`, `group`, control/patient | the subject table (`''`: built from the file names); `S.group_column = ''`: the group is the start of the ID (a column `group` is added for the comparisons) |
| `S.id_fields` | none | columns read from the file names (named tokens of a regular expression), added to the table or making it |
| `S.table_id_field`, `S.wide_by` | none | one row per subject: the token of `S.id_fields` holding the subject, each recording taking its subject's row; columns per time point: the token whose values end column names (`MADRS T0`, `MADRS T1` give `MADRS`, each recording's own value). Examples: `docs/subject_tables.md` |
| `S.comparisons`, `S.covariates`, `S.categorical_covariates` | patient − control, age, none | comparisons (conditions on the table's columns; `pair_by`: paired, with `change`: group × change, `covariates`: those of a paired comparison), covariates (text columns become indicators; numeric codes too when listed as categorical) |
| `S.exchangeability_blocks` | none | column of the blocks (site, dataset): permutations within them, a variance group per group × block |
| `S.correlations`, `S.covariate_sets` | none | correlation sets: columns (regular expression), subjects, covariates; a covariate set tests a correlation set again with other covariates. A covariate that is not a column of the subject table stops the run before anything is computed. Recordings pooled from several datasets or sites: give the dataset or site column to the correlations' covariates too, and pool only datasets with no participant in two of them |
| `S.correlation_type`, `S.correlation_test` | `'pearson'`, `'wild_bootstrap'` | or `'spearman'` (ranks: for skewed scores); or `'permutation'` (exact when feature and score are independent, but above alpha below about 100 recordings when the spread of a feature changes with the score) |
| `S.static_measures`, `S.static_families` | every measure; global, networks, regions, power | what the statistics analyse |
| `S.group_test` | `'permutation'` | or `'sign_flip'`: the null of every group comparison (feature families, PSD clusters, NBS). Permutations are exact when the groups differ only in their mean, skewed or not; sign flips also when a group is more variable, but only for symmetric values |
| `S.statistical_analysis` | `true` | `false`: features only, in the statistics and the PSD analysis. Every recording's features are written (`features_<matrix>.csv`, the spectral profile's `features_spectral.csv`, the PSD's `values_*.csv`) with the descriptive outputs (split-half reliability, group mean matrices, PSD figures), and nothing is tested (no comparison, correlation, NBS or adjustment over families). The subject table still gives the groups; with `S.analysis_name`, next to the main statistics |
| `S.n_perm`, `S.alpha`, `S.seed` | 10000, 0.05, 20261015 | permutations (a family can be selected only when 1/(`S.n_perm` + 1) ≤ `S.alpha` / families: the log says how many a run needs), level, random seed |
| `S.nbs`, `S.enrichment` | threshold 3.1, 5000 permutations, extent; 10000 | network-based statistic, network enrichment |
| `S.reliability_block`, `S.spectral_profile` | 10 s, true | split halves, spectral profile |
| `S.figures`, `S.figures_within_family` | on, on | figures of the significant results (statistics, PSD); those significant within their family only (exploratory) in `figures/within_family/`, with a `README.txt`, or (`false`) removed |
| `S.run_name`, `S.analysis_name`, `S.replace_outputs` | `main`, none, `false` | the folder of the statistics and of the PSD analysis; a variant of the statistics next to the existing ones (`<run>_<name>`); outputs made with other settings are kept and the run stops, naming the settings that differ, unless `S.replace_outputs = true` (stage 1: one `S.results` per configuration of the matrices) |
| `S.psd` | run, sensor and source levels, 8 bands (delta 1–4 … beta2 20–30 Hz), relative to 1–30 Hz, five measures, 4 s Welch segments, specparam 2–40 Hz, cluster test; `region_spectra` `'signal'`; `vertex_maps` true; `min_r2` `[]` (every fit used); `channel_share` 1 | the PSD analysis (`docs/psd.md`); its statistics use `S.comparisons`, `S.covariates`, `S.correlations`, `S.alpha`, and `S.psd.n_perm` permutations (`[]`, the default: `S.n_perm`); a region's spectrum from its signal or from the mean of its sources' PSDs; maps of every source's power (descriptive); `min_r2` leaves out the fit measures of poor specparam fits; `channel_share` below 1 (e.g. 0.9) keeps the channels that some recordings lack (NaN there; not in the cluster test) |

Settings of the network states (and of the windows, when the window mean
is not asked for, as by default) are not used here; one set to a non-default value gives
a warning (`check_settings:not_used`).

## 6. Outputs

`results/` (not shared; delete it to start afresh):

- `Connectivity/cmats/<recording>/static_cmats_<inverse>_<cap>_<atlas>_<band>.mat`:
  `static_full_cmats` (measures × regions × regions, in the order of
  `S.conn`), `static_halves` (odd and even blocks), `static_power`,
  `static_power_halves`, `info` (band, regions, channels, pieces, seconds,
  filter, settings); with the window mean (`'window_mean'`) also
  `static_cmats` (the window mean of each measure), `static_halves_window`
  (its odd and even blocks, of `static_halves_block` s per measure) and the windows of each measure in `info`
  (sizes and positions; the windowed matrices themselves are not saved). `Connectivity/stage1_summary.csv`; `iaf.csv` with
  individual bands; `stage1_group_counts.csv` when recordings failed or
  have no alpha peak with bands anchored on it (per group: recordings,
  left out, share, Fisher's p).
- `Statistics/<run_name>/Statistical analysis/`: `summary.csv` (with
  the fingerprints of the statistics' code and of the subject table, also
  in the log and `provenance_stage3.mat`),
  `families.csv`, `analysis_log.txt` (`failures.csv` when a step
  failed), `spectral_profile/`, and per
  `<inverse>_<band>_<measure>/` the families' `_group_comparison.csv` and
  `_correlations.csv` (also .xlsx: n, means and SDs, g, t or G, p, `p_maxT_family`
  and `family_p` over the family, `q_fdr` within it, `p_bb` after the
  adjustment over families, `significant`),
  `features_full.csv` (every feature of every recording),
  `static_reliability.csv`, figures ending in `full` (with the window
  mean: `features_window_mean.csv`, `static_reliability_window_mean.csv`,
  and the figures ending in `window_mean`). Power does not depend on the measure:
  it is tested once per band and inverse method, in the first measure's
  folder.
- `Statistics/<run_name>/NBS/<inverse>_<band>_<measure>/`: `NBS_<matrix>.csv`
  and `.mat`, `enrichment_<matrix>.csv`, `edges_<comparison>_<matrix>.csv`
  (`<matrix>`: `window_mean` or `full`; every
  edge's group means, difference and G), figures of the edge statistics
  and of the components with `p_both` < alpha (connectogram and brain
  view; each region keeps its network's colour, the edges are coloured
  by sign; the legend gives each network's colour and full name, the edges'
  signs and the key of the region labels).
- `PSD/<run_name>/` (the PSD analysis; the spectra kept in `PSD/spectra/`):
  `recordings.csv`, `values_<level>_<measure>.csv`, `psd_values.mat`,
  `Statistical analysis/` (`summary.csv`, `families.csv`, `clusters.csv`,
  the families' tables), `region_power_check.csv`,
  `region_point_spread.csv`, `vertex_values_<inverse>.mat`, `figures/`
  (spectra, box plots, scalp and cortex maps, clusters, the region check,
  the regions' point spread, the maps of every source's power),
  `psd_log.txt` (`docs/psd.md`).
- `provenance_*.mat`: settings, toolbox versions and summary of each step.

With `S.statistical_analysis = false` (features only), the statistics and
the PSD analysis write the features of every recording without testing
them: `features_<matrix>.csv`, the spectral profile's
`features_spectral.csv` and the PSD's `values_*.csv`, with
`static_reliability.csv` and the group mean matrices; no tables of tests,
`families.csv`, `NBS/` or PSD `Statistical analysis/`, and `summary.csv`
lists the families with status "features only" (its columns are all text:
in MATLAB, read it with `readtable(file, 'Delimiter', ',')`). For example,
next to the main statistics:
```matlab
S.statistical_analysis = false;  S.analysis_name = 'features';
run_full_pipeline(S, 'from', 2)
```

Outputs made with other settings are never replaced silently: stage 1, the
PSD analysis and the statistics compare the settings stored with the
outputs in their folder and stop, naming those that differ (another
`S.results` for other matrices, `S.analysis_name` for a variant of the
statistics, or `S.replace_outputs = true`). The PSD analysis and the
statistics store their settings when they start, so the outputs of a run
that stopped early are guarded too (one that stopped before writing any
result is simply run again). A run again with the same settings
replaces its own outputs.

## 7. Limits

**For** resting-state scalp EEG, already cleaned, compared between two
groups (or any two sets of subjects defined by the subject table) with
covariates, and correlated with scores. **Validated on** simulations,
and against reference software on adults' eyes-open resting recordings
with 60 channels (the OpenNeuro example; **Tests and validation**).

- **Cleaned data only**: no artefact removal or interpolation (average
  reference, flat channels left out; a channel SD more than 10 times the
  median gets a warning). Stretches removed by the cleaning must be
  marked by boundary events (`S.boundary_events`): joins without them are
  invisible, and the filters and the Hilbert transform run across them.
  Bands above about 30 Hz depend on the low-pass filter of the cleaning
  and on muscle activity, which the pipeline does not check.
- **Template head** by default: ICBM152 head, cortex and electrode
  positions for everyone; not for children. Another template, or each
  subject's head from a T1 MRI, can be used (`S.anatomy`,
  `tools/make_anatomy.m`); the caps are then template positions carried to
  each head through the MNI normalization, not digitised positions.
- **Source leakage**: a region's estimate mixes in its neighbours. wPLI,
  PLI, ciPLV and the orthogonalised measures ignore the zero-lag part, yet
  in simulation stronger coupling planted in the DMN also made the
  neighbouring network blocks differ (salience–DMN more than the DMN
  itself) and the NBS component spread beyond it. Read a network or edge
  result as "around these regions". Cleaning lowers the number of
  independent signals further: in ICA-cleaned recordings the 68 regions
  can be mixtures of far fewer signals than there are channels
  (`stage1_summary.csv`, `data_rank`). The same holds for a region's
  power: the PSD step reports, per region, how much of its signal comes
  from its own sources and whether a source at its centre shows most in
  it (`region_point_spread.csv`, `docs/psd.md`); a large folded region
  active as a whole can almost cancel in its own signal. A second inverse
  (`S.inv`) helps to check a regional result.
- **Same length for everyone**: every estimate depends on the amount of
  data; `S.core_duration` sets the stretch analysed, but bad segments and
  the trimmed edges of pieces still make the seconds differ (the
  statistics warn when the groups differ in seconds analysed).
- **Many bands and measures** make many families: all are adjusted for
  together, so keep those of your question. NBS p values are corrected
  over edges, not over bands and measures.
- **Statistics.**
  - Unequal groups: each statistic is turned into z on its own degrees of
    freedom before counting, so a small group much more variable than the
    other (8 vs 30, 3 × the SD) gives about nominal rates per test (0.041
    at 0.05, 0.007 at 0.01). The family-wise error of a few columns was
    0.07 at 0.05 (10 vs 25), and Freedman–Lane permutations with
    covariates are slightly liberal at strong imbalance (about 0.055 at
    0.05) (`docs/validation.md`, "Unequal groups"). The NBS is more
    affected: with a group 3 times as variable its family-wise error was
    0.19 at 0.05 (10 vs 30). `S.group_test = 'sign_flip'` (the
    residuals times random signs, PALM's `-ise`) holds these near 0.05
    when the values are symmetric, but rejects too often when they are
    skewed, as connectivity edges are (NBS with equally variable groups
    of 10 and 30: 0.12, permutations 0.045), so permutations stay
    the default (`docs/validation.md`, "Sign flips and permutations under
    the null").
  - A family can be selected only when 1/(`S.n_perm` + 1) ≤ `S.alpha` /
    families; before the tests the log counts the families (at most) and
    says how many permutations they need, with a warning when too few
    (`docs/validation.md`, "Permutation resolution"). The decision inside
    a family is family-wise: an effect spread thinly over many tests, none
    strong, is better found by the cluster tests (PSD) or by fewer,
    broader features.
  - The adjustment over families (Benjamini–Bogomolov) is guaranteed for
    independent families; the families of a run share recordings and
    measures, so report the number of families F and selected R
    (`families.csv`) with the results.
  - Exploratory, outside that adjustment: the NBS (`p_both` is corrected
    over the edges of one comparison only: 30 NBS at 0.05 give about 1.5
    false components; `q_run`, Benjamini–Hochberg over the components of
    every NBS of the run) and the network enrichment. The PSD clusters
    are decided like the other tests, in the adjustment over families
    (`cluster_p_bb`); their Benjamini–Hochberg `cluster_q` is descriptive.
  - The adjustment over families covers the families of one run of the
    statistics. Band power and the spectral profile tested there
    (families `power`, `spectral`) are adjusted apart from the PSD
    analysis, which tests band power too: the same question under two
    adjustments, so name the one reported.
  - Recordings left out (a failed recording, no alpha peak with
    `S.iaf.no_peak = 'exclude'`, an alpha peak missing in the PSD) are
    counted per group in the log, with a warning when the groups lose
    different shares (Fisher's exact test, p < 0.05). Stage 1's counts are
    also in `stage1_group_counts.csv`, and stage 1's and the PSD's in their
    provenance files. The run goes on: it does not stop when groups lose
    different shares.
  - The global family's Strength, ClustCoeff and CPL are close to copies
    of each other (highly correlated across recordings): the family is
    nearly one feature.
  - The split-half reliability compares interleaved blocks of one session:
    an upper bound of test-retest reliability.
- **Networks of the regions**: each DK-68 region takes the Yeo-7
  network holding most of its vertices (`DK68_networks.csv`:
  `rsn_yeo7_fraction`, every network's share in `frac_*`). Ten regions
  hold less than half in theirs (both caudal anterior cingulates 0.44,
  posterior cingulate 0.36 left and 0.32 right, supramarginal left 0.33,
  inferior temporal 0.41 left and 0.498 right, inferior parietal right
  0.43, pars opercularis left 0.47, superior temporal left 0.48), and 6 of
  the 34 left-right pairs fall in different networks (banks of the STS,
  caudal middle frontal, inferior temporal, medial orbitofrontal,
  posterior cingulate, superior temporal). A network result carried by
  these regions says less about that network: check the regions behind
  it.
- **Signed measures**: AEC and dwPLI can be negative. The graph features
  use the positive part of each AEC matrix (a warning when more than 5%
  of the edges are negative in the median recording: that part grows
  with the noise of the estimate), and dwPLI's signed weights. dwPLI's trials are consecutive
  epochs: with a very sharp spectral peak (under about 1 Hz wide) its
  debiasing leaves a positive bias, which a group with sharper peaks
  would show as coupling (`docs/methods.md`, step 4; longer epochs,
  `S.dwpli_epoch_cycles`, reduce it).
- **Running**: there is no file locking: two MATLAB sessions must not
  write to the same `S.results` at once. The PSD analysis computes its
  sources from `S`: run it with the settings of stage 1.
- **Designs**: two-group contrasts with linear covariates, paired
  comparisons of two recordings per subject, the group × change
  interaction of a 2 × 2 mixed design, and correlations; no models for
  more than two groups or two conditions at once (no omnibus F: each pair
  is its own comparison, its covariates estimated from that pair),
  multi-df contrasts, other interactions (group × age), one-sided tests,
  or correlations with a change; a group comparison and a correlation
  assume one recording per participant (the table check warns when a
  subject column shows otherwise). Not for MEG or intracranial data.

## 8. Tests and validation

After installing, run the tests from this folder to check your setup
(10–25 minutes; no data of yours needed):

```matlab
results = runtests('tests');  table(results)
```

Some tests are skipped, not failed: by design those of the windows and
the states, which this pipeline does not have; a test whose reference
(PALM, PERMUTOOLS, ROInets, the Brain Connectivity Toolbox, statsmodels,
wildboottest) is not installed (`docs/validation.md` says where to put
them); and a few by condition: the leadfield check of the Python route
when OpenMEEG's programs are installed (FieldTrip's route is then used),
the leadfield of a new cap (minutes and about 7 GB of memory) and the
check of the shipped tangential gain unless the environment variable
`OPENMEEG_PYTHON` names a Python with OpenMEEG's package, the head check without Brainstorm's ICBM152 head, and one LCMV check when
FieldTrip's own limit would keep the same components. The skips are
listed in the results' `Incomplete` column with the reason.

The methods are checked against reference toolboxes (Brainstorm,
FieldTrip, PALM, ROInets, PERMUTOOLS, statsmodels, wildboottest) and on
simulations with planted effects, and the connectivity measures against
Brainstorm's on recordings of the OpenNeuro example: see
`docs/validation.md`. The simulations behind its tables of the
statistics are in `tools/validation/`, one MATLAB function per table,
which reproduces it with the documented seeds and sizes
(`tools/validation/README.md`).

## 9. Reproducibility

Every random step is seeded (`S.seed`); parallel and serial runs agree up
to rounding; each step saves its settings, toolbox versions and summary;
re-running recomputes only what changed (a recording, a setting, the
code) and the statistics stop if stage 1's outputs were made with other
settings or code (not one failed family per output: the adjustment over
families would cover fewer families); a recording whose stage 1 failed
after some bands were saved is left out of every band.

Version 1.5.2 changes figures, and a few outputs. With
`S.exchangeability_blocks`, the NBS's `edges_<comparison>_<matrix>.csv`,
`enrichment_<matrix>.csv` and edge figures give the test's own statistic
(variances per group and block), not one computed without the blocks;
without blocks they are unchanged. The PSD analysis's figures, the g
columns of `region_power_check.csv` and the means, g and r of
`vertex_values_<inverse>.mat` take only the recordings its tests use (a
group of `S.groups`); they change only when the table holds others.

## More detail

- `docs/methods.md`: filters (with each band's filter length and
  transient), measures, graph metrics, statistics and the adjustment over
  families, reliability.
- `docs/validation.md`: every test and the reference it needs, the
  simulations, the usability test, the comparisons with reference
  software, the calibration of the statistics.
- `docs/psd.md`: the PSD analysis: methods, outputs, checks, validation.
- `docs/individual_alpha_frequency.md`: the individual bands.
- `docs/anatomy.md`: another head model (a template, or each subject's
  head from a T1 MRI), made with Brainstorm by `tools/make_anatomy.m`.
- `docs/references.md`: the papers to cite, with their DOIs.

## How to cite

Cite EEGSourceFC as given in `CITATION.cff` (on GitHub: "Cite this
repository"):

> Aubonnet R (2026). *EEGSourceFC: static EEG source connectivity and power
> spectra.* Version 1.5.2, MATLAB software.
> <https://github.com/PsyCoNeLab-HUB/EEGSourceFC>

Please also cite:
- the code it was built from: [var-EEG-FC](https://github.com/sahar-allouch/var-EEG-FC)
  (Allouch et al. 2023) for stage 1, and [dynCogPD](https://github.com/judytabbal/dynCogPD)
  (Duprez et al. 2022; [Joan Duprez's fork](https://github.com/jduprez/dynCogPD));
- the toolboxes it calls: FieldTrip, Brainstorm, OpenMEEG, NBS,
  restingIAF, ROInets;
- the methods you report: the inverse solution, the connectivity measure,
  the statistics.

`docs/references.md` gives each of them with its paper and DOI.

## Licence

GPL-3.0-or-later for the project's own files; the files taken from
Brainstorm are GPL-3.0, so the whole is distributed under GPL-3.0. The
full text is in `LICENSE`; `LICENSE.md` adds the notices of the
third-party code and data included here, among them the ICBM152
template's copyright notice and the HCP data use terms of the HCP-MMP1
atlas (stored in the cortex file, not used by default).
