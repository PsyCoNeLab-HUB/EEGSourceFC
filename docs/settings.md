# Settings

The settings of EEGSourceFC are fields of `S`. `pipeline_settings.m`
lists them with their defaults and meaning, except a few optional ones:
`S.toolbox_check` (`'warn'`, the default: a toolbox that differs from the
validated version, in the files the pipeline uses or, for FieldTrip and
Brainstorm, in the whole folders they come from, gives a warning; `'error'` stops; `'off'` reports
nothing, the toolboxes' fingerprints still entering the cache keys),
`S.filter_span` (2, read only with `S.filter_transition = 'window'`:
`docs/methods.md`, "Filters") and `S.stop_on_error` (false). A field left
out of `S` takes the fallback of `check_settings.m`, which for a few
differs from the template: `id_regexp` `''` (the whole file name is the
ID), `id_column` `'ID'`, `subs_info` `''` (the table built from the file names),
`network_table` `''` (no network features), `covariates` `{}` (the
template: `{'age'}`) and `comparisons` (none; the template: patient −
control); start from
`pipeline_settings.m` to get the template's values. The main settings are
in the README, section 5. The code and its messages point here for these
topics:

- **Caps** (a cap given as a file, its leadfield, the reference site):
  README, section 4, step 1 (the rows Channels and Caps).
- **The table of the filters** (each band's transition, filter length and
  transient) and the filter's transition rules (`S.filter_transition`,
  `S.filter_span`): `docs/methods.md`, "Filters".
- **Windows** (`S.window_cycles`, `S.window_length`, `S.window_overlap`,
  `S.measure_windows`) and the matrices (`S.static_matrices`):
  `docs/methods.md`, "Whole recording or windows".
- **The PSD analysis** (`S.psd`): `docs/psd.md`.
- **Paired and group × change comparisons, runs without a subject table,
  exchangeability blocks** (`S.comparisons(i).pair_by`, `.change`,
  `.covariates`, `S.id_fields`, `S.exchangeability_blocks`): README,
  section 4, step 2, and the settings table of section 5.
- **Individual bands** (`S.individual_bands`, `S.bands_individual`,
  `S.iaf`): `docs/individual_alpha_frequency.md`.
