import glob
import json
import law
import luigi
import math
import os
import shutil
import subprocess

from dhi.tasks.limits import MergeUpperLimits

from .StatInferenceTask import CardTask
from .CreateDatacardsTask import CreateDatacardsTask
from .dhi_workflow import ensure_combine_src, set_dhi_option, set_dhi_workflow

# Key of the cross-era combination in limits.json, next to the era names, and the name of
# its datacards directory. The directory name is the one ResonantLimitsTask uses too; its
# own internal key is "__combined__". A card may not declare an era of this name --
# __init__ refuses one -- so the two never collide.
COMBINED_KEY = "combined"

# combine's quantileExpected of each expected limit, by the name it is stored under
EXPECTED_QUANTILES = {"2.5": 0.025, "16": 0.16, "50": 0.5, "84": 0.84, "97.5": 0.975}

# The upper end of AsymptoticLimits' search for a limit: 200 * rMax, with the HH models' r
# in [-20, 20]. A limit at it is where the search stopped, not a limit.
LIMIT_SEARCH_CAP = 200 * 20

# The card key naming the HH physics model of the limit, in dhi's form
# (module.model_name[@option...]), e.g. dhi.models.hh_model_NNLOFix_13p6.model_default.
HH_MODEL_KEY = "hh_model"

# The point the limit is computed at: the SM couplings, with r the HH signal strength there.
SM_POINT = "kl,1,1,1"

# The quantiles of dhi's merged limits, (quantileExpected, field), as UpperLimits.load_limits
# fills them.
DHI_QUANTILES = (
    (0.5, "limit"),
    (0.84, "limit_p1"),
    (0.16, "limit_m1"),
    (0.975, "limit_p2"),
    (0.025, "limit_m2"),
)

# The dhi tasks a non-resonant limit builds that are workflows: --workflow reaches them.
DHI_LIMIT_WORKFLOWS = ("UpperLimits", "CreateWorkspace")

# text2workspace's option for allow_no_background, and the card that set it in this process
# (None: no card asked for it): the dhi setting is process-wide, so two cards of one run
# that disagree are refused rather than one of them silently taking the other's setting.
NO_BACKGROUND_ARGS = "--X-allow-no-background"
_no_background_owner = {}

# The card keys that relax this task's checks, each a YAML boolean (a quoted 'false' is
# not one, and is refused rather than read as true).
CARD_FLAGS = ("allow_no_background", "allow_incomplete_limits")


def card_flag(config, name, where):
    """A boolean card key of CARD_FLAGS, False when unset."""
    value = config.get(name, False)
    if not isinstance(value, bool):
        raise ValueError(f"{where}: '{name}' must be true or false, not {value!r}")
    return value


def parse_limits(values, observed, tolerate, where):
    """The limits of [(quantileExpected, limit)] as combine wrote them.

    combine commits each expected quantile as soon as it is computed, and a quantile it
    fails on is simply missing; a limit at LIMIT_SEARCH_CAP is where its search stopped.
    The quantiles left from an incomplete set are not limits either. So the set is
    complete, or the task raises -- unless the card allows incomplete limits
    (`allow_incomplete_limits`, the integration CI's few events), where the whole expected
    set is then recorded as null, with a warning, as is a missing or capped observed limit.
    """
    expected = {}
    for name, quantile in EXPECTED_QUANTILES.items():
        matches = [v for q, v in values if abs(q - quantile) < 1e-3]
        expected[name] = matches[0] if matches else None
    observed_values = [v for q, v in values if q == -1]
    obs = observed_values[0] if observed and observed_values else None

    def capped(v):
        return v is not None and v >= LIMIT_SEARCH_CAP * (1 - 1e-6)

    problems = [
        f"expected {n}%: not computed" for n, v in expected.items() if v is None
    ]
    problems += [
        f"expected {n}%: {v} at the search cap {LIMIT_SEARCH_CAP}"
        for n, v in expected.items()
        if capped(v)
    ]
    if observed and obs is None:
        problems.append("observed: not computed")
    elif capped(obs):
        problems.append(f"observed: {obs} at the search cap {LIMIT_SEARCH_CAP}")
    if not problems:
        return {"expected": expected, "observed": obs}
    message = f"{where}: combine did not produce valid limits ({'; '.join(problems)})"
    if not tolerate:
        raise RuntimeError(
            message + "; see combine's output above. A card can accept this with "
            "'allow_incomplete_limits: true' (meant for integration-test cards)."
        )
    print(f"WARNING: {message}; recorded as null (allow_incomplete_limits)")
    expected_ok = not any(v is None or capped(v) for v in expected.values())
    return {
        "expected": expected if expected_ok else {n: None for n in expected},
        "observed": None if obs is None or capped(obs) else obs,
    }


class NonResonantLimitsTask(CardTask):
    """The upper limits on the signal strength `r` of one non-resonant card (`--card`):
    each of its eras', and the combination of its top-level eras. Without `--card`, the
    limits of every non-resonant card (see CardTask); resonant cards are left out, they
    have ResonantLimitsTask.

    A non-resonant card has no mass to scan: the limit is one asymptotic CLs limit on the
    HH signal strength `r` at the SM couplings, per era and for the combination, with the
    card's HH physics model (`hh_model`). dhi computes it (MergeUpperLimits, a one-point scan
    of kl at 1), as ResonantLimitsTask's fits: its datacard step drops the signals outside the
    model's sample basis, and the coupling samples enter through the model's interpolation.

    Blinded (background-only Asimov, a-priori) unless --unblinded, and the two modes write
    separate outputs. An incomplete or capped set of limits raises, unless the card sets
    allow_incomplete_limits; allow_no_background lets a bin without background into the
    fit. Both are recorded in limits.json, with the model.
    """

    # Not a workflow itself. The parameter exists so that --workflow reaches the
    # CreateDatacardsTask below -- law's req() only forwards parameters both tasks declare
    # -- and NO_STR leaves it at its own default. The fits themselves run here, locally.
    workflow = luigi.Parameter(default=law.parameter.NO_STR)

    unblinded = luigi.BoolParameter(
        default=False,
        description="fit the data: also compute the observed limit, with the expected band "
        "taken after the fit to data (a-posteriori); default: blinded, expected limits "
        "only, from the background-only Asimov dataset (a-priori). Refused for a card "
        "whose data_obs is Asimov. Written to its own output, apart from the blinded one",
    )

    check_card_eras = True

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # With every card, CardTask builds the per-card tasks, which check each card here.
        if not self.all_cards:
            self.check_card(self.this_card)
            self.configure_dhi()

    def check_card(self, card):
        """Refuse, at construction, a card this task cannot do as asked."""
        family = self.get_task_family()
        if not self.is_nonresonant(card):
            raise ValueError(
                f"{family}: card '{card}' has model parameters, so it is resonant: its "
                "limits are ResonantLimitsTask's"
            )
        if COMBINED_KEY in self.get_all_eras(card):
            raise ValueError(
                f"{family}: card '{card}' declares an era named '{COMBINED_KEY}', which is "
                "the name of the cross-era combination"
            )
        config = self.get_config_data(card)
        where = self.datacard_config_path(card)
        for flag in CARD_FLAGS:
            card_flag(config, flag, where)
        hh_model = config.get(HH_MODEL_KEY)
        if not isinstance(hh_model, str) or not hh_model.strip():
            raise ValueError(
                f"{where}: a card without model parameters needs '{HH_MODEL_KEY}', the HH "
                "physics model of its limit (dhi form, e.g. "
                "dhi.models.hh_model_NNLOFix_13p6.model_default)"
            )
        if self.unblinded and self.asimov_data(config):
            raise ValueError(
                f"{family}: card '{card}' has an Asimov data_obs, so --unblinded would "
                "report the expected limit as the observed one; there is no data to unblind"
            )

    @staticmethod
    def asimov_data(config):
        """Whether the card's data_obs is the Asimov sum of its backgrounds."""
        return any(
            isinstance(p, dict) and p.get("is_data") and p.get("is_asimov_data")
            for p in config.get("processes", [])
        )

    def hh_model(self):
        return self.get_config_data(self.this_card)[HH_MODEL_KEY].strip()

    def card_flags(self):
        config = self.get_config_data(self.this_card)
        where = self.datacard_config_path(self.this_card)
        return {flag: card_flag(config, flag, where) for flag in CARD_FLAGS}

    def card_has_work(self, card):
        return self.is_nonresonant(card)

    def store_parts(self):
        # The blinding mode is part of the path: law takes an output that exists as done,
        # so with one path for both a blinded run would return an unblinded result.
        return super().store_parts() + (
            "combined",
            "unblinded" if self.unblinded else "blinded",
        )

    def requires(self):
        if self.all_cards:
            return self.card_tasks()
        return CreateDatacardsTask.req(self, branches=self.card_branches())

    def card_branches(self):
        """The CreateDatacardsTask branches of this card, as a `branches` selection: only
        they are built, so one card's limits neither wait for nor fail with another card.
        () -- the whole workflow -- when this card is every branch, as for a single card.
        """
        workflow = CreateDatacardsTask.req(self, branches=())
        branch_map = workflow.get_branch_map()
        indices = tuple(
            index
            for index, data in branch_map.items()
            if data["card"] == self.this_card
        )
        if not indices:
            raise ValueError(
                f"{self.get_task_family()}: card '{self.this_card}' has no datacards to build"
            )
        return () if len(indices) == len(branch_map) else indices

    def output(self):
        if self.all_cards:
            return {card: task.output() for card, task in self.card_tasks().items()}
        return {
            # {"limits": {era or "combined": {"expected": {quantile: limit},
            # "observed": limit or None}}, ...}; see run()
            "limits": self.local_target("limits.json"),
            "datacards": law.LocalDirectoryTarget(self.datacards_dir(COMBINED_KEY)),
        }

    def stage_datacards(self, era, remote_target):
        """Mirror an era's datacards from fs_StatInference to datacards_dir(era), returned:
        combine needs real local files. Re-staged on every run, so the mirror never goes
        stale when CreateDatacardsTask reruns within the same version."""
        local_dir = self.datacards_dir(era)
        self.check_staging_source(local_dir, [remote_target])
        local_target = law.LocalDirectoryTarget(local_dir)
        if local_target.exists():
            local_target.remove()
        part = law.LocalDirectoryTarget(is_tmp=True)
        part.touch()
        try:
            remote_target.copy_to_local(part)
            shutil.copytree(part.abspath, local_dir)
        finally:
            part.remove(silent=True)
        return local_dir

    def era_card(self, era, card_dir):
        """The one datacard of an era, at the top of its directory: the maker writes
        exactly one there for a card without parameters (datacard_combined_signals.txt,
        or datacard_<first signal>.txt without keep_all_signal_hypothesis_into_single_-
        datacard); the per-bin datacards are in subdirectories. Each top-level datacard
        holds every bin with data_obs and the backgrounds, so more than one -- a stale
        file -- would be double-counted if combined, and raises."""
        cards = sorted(glob.glob(os.path.join(card_dir, "*.txt")))
        if len(cards) != 1:
            raise RuntimeError(
                f"expected exactly one datacard at the top of {card_dir} for era {era}, "
                f"found {len(cards)}: {', '.join(os.path.basename(c) for c in cards)}"
            )
        return cards[0]

    def combine_cards(self, named_cards, out_file):
        """combineCards.py of [(name, card)] into `out_file`. The cards are given by
        absolute path, so the shape files they point to stay where they are."""
        cmd = ["combineCards.py"] + [
            f"{name}={os.path.abspath(card)}" for name, card in named_cards
        ]
        with open(out_file, "w") as f:
            subprocess.run(cmd, env=self.cmssw_env, stdout=f, check=True)
        return out_file

    def dhi_limits(self, datacard):
        """The dhi task computing the limit of `datacard` at the SM point: its output, an
        .npz, holds one record of the expected quantiles (and the observed limit)."""
        return MergeUpperLimits(
            version=self.version,
            datacards=(os.path.abspath(datacard),),
            hh_model=self.hh_model(),
            pois=("r",),
            scan_parameters=(tuple(SM_POINT.split(",")),),
            unblinded=self.unblinded,
        )

    def configure_dhi(self):
        """The settings of the dhi tasks built inside MergeUpperLimits, out of reach of
        req(), through luigi's configuration: --workflow, and allow_no_background, which
        lets text2workspace accept a datacard bin (channel x category) with no background.
        Without it the check stays, but it is made per datacard bin, not per histogram
        bin: a histogram bin without background is not caught either way.

        Set when the task is constructed, in the process that schedules: with several
        workers luigi runs run() in a forked process, and the dhi tasks MergeUpperLimits
        requires are built back in the scheduling one, which a setting made in run() never
        reaches."""
        set_dhi_workflow(self.workflow, tasks=DHI_LIMIT_WORKFLOWS)
        # the HH model's SMHiggsBuilder needs it (see ensure_combine_src)
        ensure_combine_src()
        wanted = self.card_flags()["allow_no_background"]
        other = {c: w for c, w in _no_background_owner.items() if c != self.this_card}
        if any(w != wanted for w in other.values()):
            raise ValueError(
                f"{self.get_task_family()}: card '{self.this_card}' "
                f"{'sets' if wanted else 'does not set'} allow_no_background, unlike "
                f"{', '.join(sorted(c for c, w in other.items() if w != wanted))} in the "
                "same run; dhi takes it for the whole process, so run these cards "
                "separately (--card)"
            )
        _no_background_owner[self.this_card] = wanted
        set_dhi_option(
            "CreateWorkspace", "custom_args", NO_BACKGROUND_ARGS if wanted else None
        )

    def limits_from_dhi(self, data, label):
        """{"expected": {quantile: limit}, "observed": limit or None} of dhi's merged
        limits `data` (a record array), checked by parse_limits. dhi leaves a quantile
        combine did not compute NaN."""
        values = []
        if len(data):
            record = data[0]
            fields = data.dtype.names
            pairs = list(DHI_QUANTILES)
            if self.unblinded:
                pairs.append((-1, "observed"))
            for quantile, field in pairs:
                if field in fields and math.isfinite(float(record[field])):
                    values.append((quantile, float(record[field])))
        limits = parse_limits(
            values,
            observed=self.unblinded,
            tolerate=self.card_flags()["allow_incomplete_limits"],
            where=f"{self.get_task_family()}: {label}",
        )
        print(f"{self.get_task_family()}: {label}: {limits}")
        return limits

    def run(self):
        if self.all_cards:
            # every card's limits are its requirements; nothing is left to do here
            return
        era_outputs = {
            task.branch_data["era"]: task.output()
            for task in self.requires().get_branch_tasks().values()
            if task.branch_data["card"] == self.this_card
        }
        era_cards = {
            era: self.era_card(era, self.stage_datacards(era, output))
            for era, output in era_outputs.items()
        }

        # The cross-era combination is the one place a group era and its members
        # cannot both appear: the group already *is* their combination, so a card
        # built from both would count those events twice.
        top_level = [e for e in self.get_top_level_eras() if e in era_cards]
        if not top_level:
            raise RuntimeError(
                "No datacards were found for any top-level era "
                f"({', '.join(self.get_top_level_eras())}), so there is no combined "
                "limit to write."
            )
        out_dc_dir = self.output()["datacards"]
        if out_dc_dir.exists():
            out_dc_dir.remove()
        out_dc_dir.touch()
        combined_card = self.combine_cards(
            [(e, era_cards[e]) for e in top_level],
            os.path.join(out_dc_dir.path, "datacard_combined.txt"),
        )

        if self.card_flags()["allow_no_background"]:
            print(
                f"WARNING: {self.get_task_family()}: {self.this_card}: text2workspace runs "
                f"with {NO_BACKGROUND_ARGS} (allow_no_background); a bin without "
                "background enters the fit as a signal-only term"
            )
        fits = {era: self.dhi_limits(card) for era, card in era_cards.items()}
        # With a single top-level era its own limit already is the combination.
        if len(top_level) > 1:
            fits[COMBINED_KEY] = self.dhi_limits(combined_card)
        merged = yield fits

        limits = {
            key: self.limits_from_dhi(target.load(formatter="numpy")["data"], key)
            for key, target in merged.items()
        }
        if COMBINED_KEY not in limits:
            limits[COMBINED_KEY] = limits[top_level[0]]

        self.output()["limits"].parent.touch()
        with open(self.output()["limits"].path, "w") as f:
            json.dump(
                {
                    "poi": "r",
                    "physics_model": self.hh_model(),
                    "point": SM_POINT,
                    "blinded": not self.unblinded,
                    **self.card_flags(),
                    "limits": limits,
                },
                f,
                indent=2,
            )
