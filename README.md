# StatInference

## Two ways bins get decided

Two independent things in this repository choose the binning of the shapes that go into
the datacards. They do not share code, and an analysis uses one or the other. **Neither is
part of the datacard chain**: both are offline pre-steps that produce input the chain then
consumes, so `CreateDatacardsTask` reads whatever shapes it is pointed at and does no
binning of its own.

**1. Shape-driven 2D→1D binning — `bin_opt_2d/rebin_2d.py`.** Derives bin edges from the
shapes themselves (no fits, no limits): it cuts the x axis of a 2D input into slices that
become datacard categories, and rebins y into the bins of each slice. It writes the
rebinned shapes as `<output>/<source era>/<variable>/<variable>.root`, plus the
`binning.json` recording the edges it chose, beside them.

It runs as the datacard configuration's **preprocessing step**, not as part of this
repository's logic. `PreprocessShapesTask` runs whatever `preprocess:` names, supplying
`--input`, `--output`, `--era` and `--config` (the datacard configuration); nothing here
knows what the step does, and a
configuration that declares no `preprocess:` block skips the task entirely and reads the
merged histograms as they are:

```yaml
preprocess:
  script: StatInference/bin_opt_2d/rebin_2d.py
  args: [--binning-config, config/Datacards/DL/binning_2d.yaml]
```

The knobs live with the analysis (`config/Datacards/DL/binning_2d.yaml`) because they are
analysis configuration; the derived `binning.json` lives with the shapes it produced,
because it is a product of the run rather than an input to it.

Which era is being produced decides how it is derived. A plain era is binned on its own
statistics, for a standalone limit; an era that is a key of `era_groups:` is binned on its
members' summed statistics, and those edges are then applied to each member separately --
kept in their own files, because the datacard step sums them and a per-era lnN can only be
built by scaling a sub-era's own shape.

Each base category (`SR/res2b`) becomes per-slice categories named by the `category_pattern`
knob, e.g. `{base_category}_dnn{slice_idx}`. The pattern is the analysis's choice — nothing
here assumes the sliced axis is a DNN score. `common/tools.py:CategoryNaming` both writes
those names and parses them back from that one pattern.

**2. Limit-driven binning optimisation — `bin_opt/`.** A search harness, documented below:
it builds candidate binnings, runs limits with combine for each, and ranks them. Its product
is a `hist_bins` JSON, applied at datacard time by `dc_make/binner.py`. Every module is a
script driven by `bin_opt/bin_optimization.yaml`, and it exposes no importable API.

Which one an analysis is on is visible in its configuration: the `bin_opt` path sets
`hist_bins` (as `config/x_hh_bbtautau_run2.yaml` does), while an analysis reading rebinned
shapes leaves `hist_bins` unset and instead lists the sliced `categories:` and the
`category_pattern` that names them (as HH→bbWW's CI card `config/Datacards/CI/CI_card_DL.yaml`
does). An analysis using neither simply lists the categories its input already has.

`categories:` is always taken verbatim — it is the set of directories that exist in the
input shapes, and nothing in `dc_make` derives or expands it.

## How to run binning optimisation on lxplus
Open two separate LXPLUS terminals: one for **server side** and the other for **worker side**.
Set up the environment and proxy in analysis area as usual on both terminals.
```sh
source env.sh
voms-proxy-init -voms cms -rfc -valid 192:00
cd StatInference
```
Configure the `bin_opt/bin_optimization.yaml` file for the intended analysis (resonant or nonresonant), channels, era, etc.

Get the server side script running first (it creates worker output directories) and takes about a few seconds. Then move on to the worker side terminal and run the worker side script there.
### Server side
Better to run on screen. If screen does not work, you will need to have this server script below running on an active lxplus terminal.

Example:
For the current version of code, you will need to run the following script separately for each channel.
```sh
python3 bin_opt/optimize_channel.py --channel tauTau
```

### Worker side
Running on screen is not required, jobs are submitted on HTCondor.

Example:
for HTCondor jobs, run the following:
```sh
python3 bin_opt/submitLimitWorkers.py
```
The worker script can also be run locally as following:
```sh
python3 bin_opt/rebinAndRunLimitsWorker.py --channel tauTau
```

If runtime is longer than one day, both server and workers should be restarted.
Workers directory should be removed before restarting server/workers.

E.g.
```sh
rm -r output/binning_v2/tauTau_2018/workers
```

## Member uncertainties (QCD scale, PDF)

A shape uncertainty can be given as a set of member histograms instead of an Up/Down pair:
the QCD-scale points or the members of a Hessian PDF set. The card lists them under
`members:`, and the datacard maker reduces them to Up/Down (`envelope` or `hessian`, with an
optional reference member and alpha_s pair) on the shape that enters the bin -- after the
sub-eras of a meta-era are summed and in the final binning, since the reduction is not
linear. See `dc_make/member_reduction.py` for the syntax and the formulas;
`test/test_member_reduction.py` checks them (no ROOT needed).

## Datacard cards

The chain builds the datacard *cards* the analysis's `global.yaml` names in its
`StatInference` block: either `cards:`, each card's name and file (paths relative to the
analysis), or `config:`, a single card, which then goes by its file name. Setting both is an
error.

```yaml
StatInference:
  cards:
    DL_spin0: config/Datacards/DL/dl_spin0.yaml
    DL_spin2: config/Datacards/DL/dl_spin2.yaml
```

The name is used for the law branches (`{card, era[, mass]}`), the output paths
(`Datacards/<card>/<era>/...`, `ResonantLimitsTask/<card>/...`, `LimitPlots/<card>`,
`ImpactPlots/<card>`); it does not appear in the datacards.

- **`--card <name>`** on `ResonantLimitsTask`, `PlotResonantLimitsTask`,
  `PlotPullsAndImpactsTask` and `NonResonantLimitsTask` builds (and, for a card with
  `preprocess:`, preprocesses) and fits that card only. Without it they run every card; the plot tasks leave out (and name) a card that
  declares no plots, and each limits task leaves out the cards of the other kind (see
  *Non-resonant cards*).
- `--era` must still hold the eras of **every** card, also with `--card`: the datacard
  workflows' branch maps are built over all cards. A task refuses a missing era when it is
  constructed.
- The `StatInference` block's `param_values` (restricting the masses) and `hist_bins` apply
  to every card. `param_values` builds each card for the requested masses it declares, and a
  mass no card declares is refused; a global `hist_bins` overrides every card's own.
- **The output paths changed** with the cards (a `<card>` level): run under a new
  `--version`, not one produced before. Reusing one leaves `ResonantLimitsAndHistPlotTask`'s
  marker complete (it ignores eras and cards), and old `LimitPlots/`/`ImpactPlots/` entries or
  HTCondor job files can be mistaken for the new ones.

A card can `include:` shared files, paths relative to the including file. The merge is strict
and never overrides: `processes`, `uncertainties`, `limit_plots` and `impact_plots` are joined
and an entry name defined twice raises; every other top-level key is set in one file only.
Includes do not nest. A key written twice in one file raises too (YAML itself would keep the
last); keys brought in by a `<<:` merge may be overridden. A card without `include:` reads as
before, except for those checks. To see a card merged, with the file each setting comes from:

```bash
python3 StatInference/common/card_config.py <card.yaml>
```

The chain hands its scripts (the preprocess step, `create_datacards.py`) the merged card as one
file, `card_config.yaml`, kept next to their output. See `common/card_config.py` for the rules.

## Non-resonant cards

A card whose model has no parameters is non-resonant:

```yaml
model:
  parameters: [ ]
  input_file_pattern: ${ERA}/ggF_DNN_HH/ggF_DNN_HH.root
```

It has no mass scan: `CreateDatacardsTask` builds one branch per card era, with mass `None`
(the `{card, era, mass}` layout of the resonant cards), writes it to
`Datacards/<card>/<era>/` without a mass directory and passes no `--param_values`; a global
`param_values` does not restrict it. Its signals are the model's one point, so every
uncertainty that names them applies to them. `parameters` must be a list, and only an empty
one makes a card non-resonant. The top-level `type:` key is not read.

Refused when a task is constructed (so `law run` stops before scheduling): a `parameters`
that is not a list, a non-resonant card with a `preprocess:` step or without `hh_model`, a
card of the wrong kind
for a limits task (also a single card without `--card`), a run in which no card is of the
task's kind, and the per-card checks of `NonResonantLimitsTask` below.

- **`hh_model`** (required on a non-resonant card) names the HH physics model of the limit
  in dhi's form, e.g. `dhi.models.hh_model_NNLOFix_13p6.model_default`. The card's signal
  processes are named as the model labels its samples (`<label>` or `<label>_<suffix>`);
  dhi drops the signals outside the model's sample basis when it combines the datacards.
- **`NonResonantLimitsTask`** computes the asymptotic CLs upper limit on the HH signal
  strength `r` at the SM couplings, for each card era and for the combination of its
  top-level eras, through dhi (`MergeUpperLimits` with the card's `hh_model`, a one-point
  scan of `kl` at 1), as `ResonantLimitsTask` does its fits. `--workflow` reaches dhi's
  `UpperLimits` and `CreateWorkspace`. These dhi settings are made when the task is
  constructed, in the process that schedules (with several workers luigi runs `run()` in a
  forked process, which the dhi tasks never see). The task also points `COMBINE_SRC` at
  FLAF's own combine (`$FLAF_COMBINE_PATH`) when neither it nor `CMSSW_BASE` is set: the HH
  models' `SMHiggsBuilder` needs it for combine's Higgs data tables. Both reach the dhi
  commands of the `law run` itself, not dhi jobs on HTCondor. It writes
  `NonResonantLimitsTask/<card>/combined/<blinded|unblinded>/limits.json`:

  ```json
  {"poi": "r", "physics_model": "<hh_model>", "point": "kl,1,1,1", "blinded": true,
   "allow_no_background": false, "allow_incomplete_limits": false,
   "limits": {"<era>": {"expected": {"2.5": ..., "16": ..., "50": ..., "84": ..., "97.5": ...},
                        "observed": null},
              "combined": {...}}}
  ```

  and the combined card to `Datacards/<card>/combined`. A card era may not be named
  `combined`. The top of each era's datacard directory must hold exactly one datacard.
- **Blinding.** By default the limits are expected only, from the background-only Asimov
  dataset (a-priori). `--unblinded` fits the data: it adds the observed limit, and the
  expected band is then taken after the fit (a-posteriori). It is refused for a card whose
  `data_obs` is Asimov. The two modes write separate outputs, so a default run never reads
  an unblinded result.
- **Incomplete fits.** combine can exit 0 with some quantiles missing (dhi leaves them NaN),
  and a limit at the
  upper end of its search (200 × rMax) is where the search stopped, not a limit. Either one
  makes the task raise, unless the card sets `allow_incomplete_limits: true`. Then the
  whole expected set (or the observed limit) is recorded as `null`, with a warning.
- **`allow_no_background: true`** passes `--X-allow-no-background` to dhi's
  `text2workspace.py` (`[CreateWorkspace] custom_args`, set for the whole process, so two
  cards of one run that disagree on it are refused), which accepts a datacard bin (channel ×
  category) without
  background; the bin enters the fit as a signal-only term. It prints a warning and is
  recorded in `limits.json`. The check it lifts is per datacard bin: a histogram bin
  without background is not caught either way. Such a card also needs
  `allow_zero_integral: true` on its Asimov `data_obs`, or the datacard step refuses the
  empty histogram.
- Both flags must be YAML booleans, and both are meant for integration-test cards, whose
  few events can leave a bin empty or a fit unfinished. Analysis cards leave them unset.
- **`NonResonantLimitsAndHistPlotTask`** is the counterpart of
  `ResonantLimitsAndHistPlotTask`: the limits and the HistPlots of the histograms behind them.
  Both wrappers plot the cards' variables only (HistPlotTask's `variables`), and refuse at
  construction a card variable that the active `histTuple_flavor` does not have. The
  non-resonant one also refuses, a card discriminant that the plots would draw with data and
  no blinding: its `histograms.yaml` entry needs `blind` or `blind_ranges`, or global.yaml
  `plot_wantData_<variable>: false`.
- `ResonantLimitsTask`, `PlotResonantLimitsTask` and `PlotPullsAndImpactsTask` leave
  non-resonant cards out, and `NonResonantLimitsTask` resonant ones.

## Datacard issues

`create_datacards.py` writes, next to the datacards, one JSON file per parameter point with
the non-fatal problems met while building them: `datacard_issues_<param>.json` (for example
`datacard_issues_MX_300.json`; `datacard_issues.json` for a card with no single parameter
point). It is named per point because the limits step stages every mass point of a card into
one directory. The file holds a `summary` of counts and one list per category
(`dc_make/issues.py`):

- `nominal_fallbacks`: shape variations replaced by the nominal shape, because they could not
  be made into a valid histogram. Each record gives the reasons (`zero_integral`,
  `negative_integral`, `non_finite_bins`, `negative_bin_in_signal_bins`,
  `negative_bin_beyond_n_sigma`, `negative_bin_not_allowed`, `negative_bins_exceed_donors`,
  `zero_integral_after_balancing`), the nominal and varied bins, and how the uncertainty
  entered the card there (`treatment`: `shape`, `lnN` or `ignored`). A warning is printed for
  each, except where nominal and variation are both empty (a process with no events in the
  bin, `empty_nominal` and `empty_variation`).
- `negative_bins_rebalanced`: nominal or varied shapes whose negative bins were set to zero and
  balanced against other bins.
- `empty_nominals`: nominal shapes accepted with a zero or negative integral.
- `skipped_signals`: signal processes left out of a bin for lack of a nominal shape.
- `ignored_uncertainties`: uncertainties dropped from a bin as below the lnN threshold.
- `unused_uncertainties`: configured uncertainties that reached no bin of the card.

Non-finite numbers are written as the strings `"nan"`, `"inf"` and `"-inf"`, so the file is
standard JSON. `test/test_datacard_issues.py` checks it (needs ROOT; not in the `unit-tests`
workflow), and `test/test_issues.py` the file name and the reasons (no ROOT; in the workflow).

## Unit tests

`test/test_law_chain.py` checks the law tasks on the real FLAF and law classes over a scratch
analysis (`test/statinference_fixture.py`): for each card, what it writes, which merged
histograms it reads and the commands it runs. `test/test_card_eras.py` checks the card
workflows over several eras, and `test/test_shape_plots.py` which histograms the shape plots
of a card show, for categories read through `input_categories`.
`test/test_card_config.py` checks the card loader's merge rules and a chain over several
cards, one of them with an include. `test/test_nonresonant.py` checks a non-resonant card next
to a resonant one: its branches, outputs and inputs, which task takes which card, the
configurations refused at construction, the variables each wrapper plots,
`NonResonantLimitsTask.run()` with combineCards.py and dhi mocked, and the checks of the
limits (`parse_limits`).
They need no ROOT, Combine or dhi. The `unit-tests` workflow runs them against a pinned FLAF
commit; to run them locally, put a FLAF checkout at that commit (`ref:` in
`.github/workflows/unit-tests.yaml`) next to this one and run from the directory holding both:

```bash
pip install pyyaml numpy luigi==3.8.1 law==0.1.21 pytest
PYTHONPATH=$PWD python -m pytest -q StatInference/test/test_law_chain.py \
    StatInference/test/test_card_eras.py StatInference/test/test_shape_plots.py \
    StatInference/test/test_card_config.py StatInference/test/test_external_limits.py \
    StatInference/test/test_storage_keys.py StatInference/test/test_nonresonant.py \
    StatInference/test/test_multivalue_lnn.py
```
