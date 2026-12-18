#!/usr/bin/env python3
"""Non-resonant cards: a model without parameters (`parameters: [ ]`), next to a resonant one.

On the scratch analysis of statinference_fixture, with global.yaml's StatInference `cards:`
holding the resonant card R (MX scan) and the non-resonant card N:

* CreateDatacardsTask has, after R's (card era, mass) branches, one branch per card era of N
  whose mass is None, also with a global `param_values`; N's datacards go to
  `Datacards/N/<era>`, without a mass directory, and each N branch reads N's one variable
  from each of its card era's sub-eras.
* ResonantLimitsTask and the resonant plot tasks leave N out, NonResonantLimitsTask leaves
  R out; each limits task refuses the other kind's card, and each wrapper a configuration
  without a card of its kind, when it is constructed.
* Refused at construction: a `parameters` that is not a list, a non-resonant card with
  `preprocess:` or without `hh_model`, a card era named like the cross-era combination, a
  card flag that is not a boolean, --unblinded on a card whose data_obs is Asimov, and a
  wrapper that would plot a card's discriminant with data and no blinding.
* Each wrapper's HistPlotTask plots its cards' variables only, and a card variable that the
  active histogram flavour does not have is refused.
* NonResonantLimitsTask.run(), with combineCards.py and dhi mocked: one dhi limit at the
  SM point per era and for the combination of the top-level eras only, with the card's HH
  model and the blinding of the task, --X-allow-no-background for dhi's workspaces only
  with the card flag, a quantile dhi left NaN refused, the blinded and unblinded results in
  separate outputs, and more than one top-level datacard of an era refused.
* parse_limits: a complete set is kept; an incomplete set or a limit at the search cap
  raises, unless the card allows incomplete limits, where the whole expected set is null.
"""

import json
import law
import os
import shutil
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import statinference_fixture as fx  # noqa: E402

#: the module of NonResonantLimitsTask, as imported by the fixture
nonres_module = sys.modules[fx.si.NonResonantLimitsTask.__module__]

VERSION = "v_nonres"
HISTS_VERSION = "v_hists"

CARDS = (
    "cards:\n"
    "    R: config/Datacards/card.yaml\n"
    "    N: config/Datacards/card_nonres.yaml"
)


def nonres_card(replace=None, append=""):
    """The fixture's non-resonant card with {old: new} replaced and `append` added."""
    text = fx.NONRES_CARD
    for old, new in (replace or {}).items():
        assert old in text, old
        text = text.replace(old, new)
    return text + append


class ScratchAnalysis(unittest.TestCase):
    #: the StatInference block's card(s), in place of the fixture's `config:`
    statinference = CARDS
    #: extra files of the scratch analysis: {path: text}
    extra_files = {}

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="statinference_nonres_")
        cls.ana = fx.make_analysis(cls.tmp, "config/Datacards/card.yaml")
        for path, text in cls.extra_files.items():
            fx.write(os.path.join(cls.ana, path), text)
        global_yaml = os.path.join(cls.ana, "config", "global.yaml")
        with open(global_yaml) as f:
            text = f.read()
        fx.write(
            global_yaml,
            text.replace(
                "  config: config/Datacards/card.yaml", f"  {cls.statinference}"
            ),
        )
        cls.env = mock.patch.dict(
            os.environ,
            {
                "ANALYSIS_PATH": cls.ana,
                "ANALYSIS_DATA_PATH": os.path.join(cls.tmp, "data"),
            },
        )
        cls.env.start()

    @classmethod
    def tearDownClass(cls):
        cls.env.stop()
        fx.clear_process_caches()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def setUp(self):
        fx.clear_process_caches()
        nonres_module._no_background_owner.clear()
        nonres_module.set_dhi_option("CreateWorkspace", "custom_args", None)

    def task(self, cls, eras=fx.ERAS, **kwargs):
        return cls(version=VERSION, era=eras, hists_version=HISTS_VERSION, **kwargs)

    def store(self, *path):
        return os.path.join(self.tmp, "store", "default", VERSION, *path)

    def assertRefused(self, cls, text, **kwargs):
        with self.assertRaises(ValueError) as raised:
            self.task(cls, **kwargs)
        self.assertIn(text, str(raised.exception))


class NonResonantChain(ScratchAnalysis):
    def test_one_branch_per_card_era_with_mass_none(self):
        workflow = self.task(fx.si.CreateDatacardsTask)
        self.assertEqual(
            list(workflow.get_branch_map().values()),
            [
                {"card": "R", "era": era, "mass": mass}
                for era in fx.CARD_ERAS
                for mass in fx.MASSES
            ]
            + [{"card": "N", "era": era, "mass": None} for era in fx.CARD_ERAS],
        )

    def test_kinds(self):
        task = self.task(fx.si.CreateDatacardsTask)
        self.assertFalse(task.is_nonresonant("R"))
        self.assertTrue(task.is_nonresonant("N"))
        self.assertEqual(task.get_masses("N"), [None])

    def test_nonresonant_outputs_have_no_mass_directory(self):
        branches = self.task(fx.si.CreateDatacardsTask).get_branch_tasks().values()
        nonres = [b for b in branches if b.branch_data["card"] == "N"]
        self.assertEqual(len(nonres), len(fx.CARD_ERAS))
        for branch in nonres:
            self.assertEqual(
                branch.output().abspath,
                self.store("Datacards", "N", branch.branch_data["era"]),
            )

    def test_nonresonant_inputs_are_its_variable_in_each_sub_era(self):
        branches = self.task(fx.si.CreateDatacardsTask).get_branch_tasks().values()
        for branch in branches:
            if branch.branch_data["card"] != "N":
                continue
            card_era = branch.branch_data["era"]
            with self.subTest(era=card_era):
                self.assertEqual(
                    sorted((r.hist_era, r.variable) for r in branch.requires()),
                    sorted((era, fx.NONRES_VARIABLE) for era in fx.SUB_ERAS[card_era]),
                )

    def test_no_preprocessing_for_the_nonresonant_card(self):
        preprocess = self.task(fx.si.PreprocessShapesTask)
        self.assertNotIn(
            "N", {data["card"] for data in preprocess.get_branch_map().values()}
        )

    def test_each_limit_task_does_its_own_kind(self):
        resonant = self.task(fx.si.ResonantLimitsTask)
        nonres = self.task(fx.si.NonResonantLimitsTask)
        self.assertEqual(list(resonant.card_tasks()), ["R"])
        self.assertEqual(list(nonres.card_tasks()), ["N"])

    def test_the_resonant_plot_tasks_leave_the_nonresonant_card_out(self):
        original = fx.si.StatInferenceTask.get_config_data

        def with_plots(task, card=None):
            # every card declares plots; only the resonant one may make them
            data = dict(original(task, card))
            data["limit_plots"] = data["impact_plots"] = [{"name": "p"}]
            return data

        for cls in (fx.si.PlotResonantLimitsTask, fx.si.PlotPullsAndImpactsTask):
            with self.subTest(cls=cls.__name__), mock.patch.object(
                fx.si.StatInferenceTask, "get_config_data", with_plots
            ):
                self.assertEqual(list(self.task(cls).card_tasks()), ["R"])

    def test_the_other_kind_of_card_is_refused(self):
        for cls, card in (
            (fx.si.ResonantLimitsTask, "N"),
            (fx.si.NonResonantLimitsTask, "R"),
        ):
            with self.subTest(task=cls.__name__, card=card):
                self.assertRefused(cls, f"card '{card}'", card=card)

    def test_the_blinding_mode_is_part_of_the_output(self):
        blinded = self.task(fx.si.NonResonantLimitsTask, card="N")
        unblinded = self.task(fx.si.NonResonantLimitsTask, card="N", unblinded=True)
        self.assertNotEqual(
            blinded.output()["limits"].path, unblinded.output()["limits"].path
        )
        self.assertIn(os.sep + "blinded" + os.sep, blinded.output()["limits"].path)
        self.assertIn(os.sep + "unblinded" + os.sep, unblinded.output()["limits"].path)


class GlobalParamValues(ScratchAnalysis):
    """A global `param_values` restricts the resonant masses only."""

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        path = os.path.join(cls.ana, "config", "global.yaml")
        with open(path) as f:
            text = f.read()
        fx.write(
            path, text.replace("  hist_bins:", "  param_values: [ 300 ]\n  hist_bins:")
        )

    def test_the_nonresonant_card_keeps_its_branches(self):
        workflow = self.task(fx.si.CreateDatacardsTask)
        self.assertEqual(
            list(workflow.get_branch_map().values()),
            [{"card": "R", "era": era, "mass": 300} for era in fx.CARD_ERAS]
            + [{"card": "N", "era": era, "mass": None} for era in fx.CARD_ERAS],
        )


class OnlyResonant(ScratchAnalysis):
    statinference = "config: config/Datacards/card.yaml"

    def test_the_nonresonant_tasks_refuse_at_construction(self):
        for cls in (
            fx.si.NonResonantLimitsTask,
            fx.si.NonResonantLimitsAndHistPlotTask,
        ):
            with self.subTest(cls=cls.__name__):
                self.assertRefused(cls, "it is resonant")


class OnlyNonResonant(ScratchAnalysis):
    statinference = "config: config/Datacards/card_nonres.yaml"

    def test_the_resonant_tasks_refuse_at_construction(self):
        for cls in (fx.si.ResonantLimitsTask, fx.si.ResonantLimitsAndHistPlotTask):
            with self.subTest(cls=cls.__name__):
                self.assertRefused(cls, "non-resonant")


class Blinding(ScratchAnalysis):
    """NonResonantLimitsAndHistPlotTask refuses to plot an unblinded card discriminant."""

    statinference = "config: config/Datacards/card_nonres.yaml"

    def with_entry(self, entry, global_extra=""):
        """The histograms.yaml entry of the card's variable set to `entry` (YAML lines),
        and `global_extra` appended to global.yaml; returns a restore function."""
        paths = [
            os.path.join(self.ana, "config", "plot", "histograms.yaml"),
            os.path.join(self.ana, "config", "global.yaml"),
        ]
        originals = []
        for path in paths:
            with open(path) as f:
                originals.append(f.read())
        fx.write(paths[0], originals[0] + f"{fx.NONRES_VARIABLE}:\n{entry}")
        fx.write(paths[1], originals[1] + global_extra)
        fx.clear_process_caches()

        def restore():
            for path, text in zip(paths, originals):
                fx.write(path, text)
            fx.clear_process_caches()

        return restore

    def test_an_unblinded_discriminant_is_refused(self):
        restore = self.with_entry('  x_bins: "10|0:1"\n')
        try:
            self.assertRefused(
                fx.si.NonResonantLimitsAndHistPlotTask, "unblinded discriminant"
            )
        finally:
            restore()

    def test_a_blinded_one_is_plotted(self):
        for entry, extra in (
            ('  x_bins: "10|0:1"\n  blind_ranges: [ 0.5, 1.0 ]\n', ""),
            ('  x_bins: "10|0:1"\n', f"plot_wantData_{fx.NONRES_VARIABLE}: false\n"),
        ):
            with self.subTest(entry=entry, extra=extra):
                restore = self.with_entry(entry, extra)
                try:
                    self.task(fx.si.NonResonantLimitsAndHistPlotTask)
                finally:
                    restore()


class PlotVariables(ScratchAnalysis):
    """Each wrapper plots its cards' variables only, and refuses one that the active
    histogram flavour does not have."""

    def hist_plot(self, cls):
        (plot,) = [
            t for t in self.task(cls).requires() if type(t).__name__ == "HistPlotTask"
        ]
        return plot

    def test_the_cards_variables(self):
        self.assertEqual(
            self.hist_plot(fx.si.NonResonantLimitsAndHistPlotTask).variables,
            fx.NONRES_VARIABLE,
        )
        self.assertEqual(
            self.hist_plot(fx.si.ResonantLimitsAndHistPlotTask).variables,
            "DNN_m300_vs_HME,DNN_m500_vs_HME",
        )

    def test_a_variable_outside_the_flavour_is_refused(self):
        global_yaml = os.path.join(self.ana, "config", "global.yaml")
        with open(global_yaml) as f:
            original = f.read()
        flavour = f"DNN_m300_vs_HME, DNN_m500_vs_HME, {fx.NONRES_VARIABLE} ]"
        assert original.count(flavour) == 1
        cases = (
            (
                fx.si.NonResonantLimitsAndHistPlotTask,
                "DNN_m300_vs_HME, DNN_m500_vs_HME ]",
                fx.NONRES_VARIABLE,
            ),
            (
                fx.si.ResonantLimitsAndHistPlotTask,
                f"DNN_m300_vs_HME, {fx.NONRES_VARIABLE} ]",
                "DNN_m500_vs_HME",
            ),
        )
        try:
            for cls, reduced, variable in cases:
                with self.subTest(cls=cls.__name__):
                    fx.write(global_yaml, original.replace(flavour, reduced))
                    fx.clear_process_caches()
                    with self.assertRaises(ValueError) as raised:
                        self.task(cls)
                    message = str(raised.exception)
                    self.assertIn("does not plot", message)
                    self.assertIn(variable, message)
        finally:
            fx.write(global_yaml, original)
            fx.clear_process_caches()


class StagingSource(ScratchAnalysis):
    """Staging refuses a datacard output that the local mirror overlaps, which clearing
    the mirror would delete; a remote or separate local output passes."""

    statinference = "config: config/Datacards/card_nonres.yaml"

    def test_overlapping_local_output_is_refused(self):
        task = self.task(fx.si.NonResonantLimitsTask)
        local_dir = task.datacards_dir(fx.ERA_A)
        for source in (
            local_dir,
            os.path.join(local_dir, "sub"),
            os.path.dirname(local_dir),
        ):
            with self.subTest(source=source):
                with self.assertRaises(RuntimeError) as raised:
                    task.check_staging_source(
                        local_dir, [law.LocalDirectoryTarget(source)]
                    )
                self.assertIn("would be deleted", str(raised.exception))
        task.check_staging_source(
            local_dir,
            [law.LocalDirectoryTarget(os.path.join(self.tmp, "elsewhere")), object()],
        )


class CombineSrc(unittest.TestCase):
    """ensure_combine_src: COMBINE_SRC for the HH model's SMHiggsBuilder, from FLAF's own
    combine, only when neither it nor CMSSW_BASE is set."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="statinference_combine_src_")
        os.makedirs(os.path.join(self.tmp, "data", "lhc-hxswg"))
        self.ensure = sys.modules[
            fx.si.NonResonantLimitsTask.__module__
        ].ensure_combine_src

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_set_from_flaf_combine(self):
        env = {"FLAF_COMBINE_PATH": self.tmp}
        self.assertEqual(self.ensure(env), self.tmp)
        self.assertEqual(env["COMBINE_SRC"], self.tmp)

    def test_an_existing_setting_wins(self):
        for env in (
            {"FLAF_COMBINE_PATH": self.tmp, "COMBINE_SRC": "/elsewhere"},
            {"FLAF_COMBINE_PATH": self.tmp, "CMSSW_BASE": "/cmssw"},
        ):
            with self.subTest(env=dict(env)):
                before = dict(env)
                self.ensure(env)
                self.assertEqual(env, before)

    def test_left_unset_without_a_usable_combine(self):
        for env in ({}, {"FLAF_COMBINE_PATH": os.path.join(self.tmp, "absent")}):
            with self.subTest(env=dict(env)):
                self.assertIsNone(self.ensure(env))
                self.assertNotIn("COMBINE_SRC", env)


class Refused(ScratchAnalysis):
    """Card configurations refused when a task is constructed."""

    statinference = "config: config/Datacards/card_nonres.yaml"
    #: {card file name: (card text, task class, expected text in the error, task kwargs)}
    cases = {
        "parameters_missing": (
            nonres_card({"  parameters: [ ]\n": ""}),
            "NonResonantLimitsTask",
            "parameters: [ ]",
            {},
        ),
        "parameters_null": (
            nonres_card({"  parameters: [ ]\n": "  parameters:\n"}),
            "NonResonantLimitsTask",
            "must be a list",
            {},
        ),
        "preprocess": (
            nonres_card(append=fx.PREPROCESS),
            "NonResonantLimitsTask",
            "`preprocess:` step is not supported",
            {},
        ),
        "era_combined": (
            nonres_card({fx.GROUP: "combined"}),
            "NonResonantLimitsTask",
            "'combined'",
            {},
        ),
        "hh_model_missing": (
            nonres_card({f"hh_model: {fx.HH_MODEL}\n": ""}),
            "NonResonantLimitsTask",
            "needs 'hh_model'",
            {},
        ),
        "quoted_flag": (
            nonres_card(append="allow_no_background: 'false'\n"),
            "NonResonantLimitsTask",
            "must be true or false",
            {},
        ),
        "unblinded_asimov": (
            nonres_card(
                {"    is_data: true\n": "    is_data: true\n    is_asimov_data: true\n"}
            ),
            "NonResonantLimitsTask",
            "Asimov data_obs",
            {"unblinded": True},
        ),
    }
    extra_files = {
        f"config/Datacards/{name}.yaml": text for name, (text, *_) in cases.items()
    }

    def test_refused(self):
        global_yaml = os.path.join(self.ana, "config", "global.yaml")
        with open(global_yaml) as f:
            original = f.read()
        try:
            for name, (_, cls_name, text, kwargs) in self.cases.items():
                with self.subTest(case=name):
                    fx.write(
                        global_yaml,
                        original.replace(
                            "config/Datacards/card_nonres.yaml",
                            f"config/Datacards/{name}.yaml",
                        ),
                    )
                    fx.clear_process_caches()
                    self.assertRefused(getattr(fx.si, cls_name), text, **kwargs)
        finally:
            fx.write(global_yaml, original)


class LimitsRun(ScratchAnalysis):
    """NonResonantLimitsTask.run() on the non-resonant card, with combineCards.py and dhi
    mocked."""

    statinference = "config: config/Datacards/card_flags.yaml"
    extra_files = {"config/Datacards/card_flags.yaml": nonres_card()}

    def set_card(self, append=""):
        fx.write(
            os.path.join(self.ana, "config", "Datacards", "card_flags.yaml"),
            nonres_card(append=append),
        )
        fx.clear_process_caches()

    @staticmethod
    def merged(unblinded, nan=()):
        """dhi's merged limits at the SM point, with the fields `nan` left NaN."""
        import numpy as np

        fields = ["kl", "limit", "limit_p1", "limit_m1", "limit_p2", "limit_m2"]
        values = [1.0, 3.0, 4.0, 2.0, 5.0, 1.0]
        if unblinded:
            fields.append("observed")
            values.append(3.5)
        values = [float("nan") if f in nan else v for f, v in zip(fields, values)]
        return np.array([tuple(values)], dtype=[(f, np.float32) for f in fields])

    def run_limits(self, extra_cards=(), nan=(), **kwargs):
        """run() with every era staged as one datacard (plus `extra_cards` in each);
        returns (combineCards.py commands, {key: dhi task kwargs}, CreateWorkspace's
        custom_args, limits.json)."""
        task = self.task(fx.si.NonResonantLimitsTask, **kwargs)
        commands = []
        built = {}

        def stage(era, output):
            local_dir = task.datacards_dir(era)
            for name in ("datacard_combined_signals.txt",) + tuple(extra_cards):
                fx.write(os.path.join(local_dir, name), f"card {era}\n")
            return local_dir

        def run(cmd, env=None, cwd=None, stdout=None, check=None):
            commands.append(list(cmd))
            stdout.write("combined\n")

        def merge_task(**params):
            return params

        def target(params):
            data = self.merged(params["unblinded"], nan)
            return mock.Mock(load=mock.Mock(return_value={"data": data}))

        with mock.patch.object(
            task, "stage_datacards", side_effect=stage
        ), mock.patch.object(
            nonres_module, "subprocess", mock.Mock(run=run)
        ), mock.patch.object(
            nonres_module, "MergeUpperLimits", mock.Mock(side_effect=merge_task)
        ), mock.patch.object(
            type(task), "cmssw_env", new_callable=mock.PropertyMock
        ):
            gen = task.run()
            fits = next(gen)
            built.update(fits)
            try:
                gen.send({key: target(params) for key, params in fits.items()})
            except StopIteration:
                pass
        config = nonres_module.luigi.configuration.get_config()
        custom_args = config.get("CreateWorkspace", "custom_args", None)
        with open(task.output()["limits"].path) as f:
            return commands, built, custom_args, json.load(f)

    def tearDown(self):
        self.set_card()
        nonres_module.set_dhi_option("CreateWorkspace", "custom_args", None)
        shutil.rmtree(os.path.join(self.tmp, "data"), ignore_errors=True)

    def test_per_era_and_the_top_level_combination(self):
        commands, fits, _, result = self.run_limits()
        self.assertEqual(sorted(result["limits"]), sorted(fx.CARD_ERAS + ["combined"]))
        self.assertEqual(len(commands), 1)
        self.assertEqual(commands[0][0], "combineCards.py")
        # the group and the standalone era, never the group's member as well
        self.assertEqual(
            sorted(arg.split("=")[0] for arg in commands[0][1:]),
            sorted([fx.GROUP, fx.ERA_C]),
        )
        # one dhi limit per card era, and one for the combination
        self.assertEqual(sorted(fits), sorted(fx.CARD_ERAS + ["combined"]))
        self.assertTrue(
            fits["combined"]["datacards"][0].endswith("datacard_combined.txt")
        )
        self.assertEqual(
            result["limits"]["combined"]["expected"],
            {"2.5": 1.0, "16": 2.0, "50": 3.0, "84": 4.0, "97.5": 5.0},
        )

    def test_the_hh_model_at_the_sm_point(self):
        _, fits, _, result = self.run_limits()
        for params in fits.values():
            self.assertEqual(params["hh_model"], fx.HH_MODEL)
            self.assertEqual(params["pois"], ("r",))
            self.assertEqual(params["scan_parameters"], (("kl", "1", "1", "1"),))
        self.assertEqual(result["physics_model"], fx.HH_MODEL)
        self.assertEqual(result["poi"], "r")

    def test_blinded_by_default(self):
        _, fits, _, result = self.run_limits()
        self.assertTrue(result["blinded"])
        for params in fits.values():
            self.assertFalse(params["unblinded"])
        self.assertIsNone(result["limits"]["combined"]["observed"])

    def test_unblinded_fits_the_data_into_its_own_output(self):
        _, fits, _, result = self.run_limits(unblinded=True)
        self.assertFalse(result["blinded"])
        for params in fits.values():
            self.assertTrue(params["unblinded"])
        self.assertEqual(result["limits"]["combined"]["observed"], 3.5)
        self.assertFalse(
            self.task(fx.si.NonResonantLimitsTask).output()["limits"].exists()
        )

    def test_no_background_only_with_the_card_flag(self):
        for append, expected in (("", False), ("allow_no_background: true\n", True)):
            with self.subTest(flag=expected):
                self.set_card(append)
                _, _, custom_args, result = self.run_limits()
                self.assertEqual(
                    custom_args == "--X-allow-no-background", expected, custom_args
                )
                self.assertEqual(result["allow_no_background"], expected)
                shutil.rmtree(os.path.join(self.tmp, "data"), ignore_errors=True)

    def test_no_background_is_set_at_construction(self):
        # luigi runs run() in a forked process with several workers, and the dhi tasks
        # are built back in the scheduling one: the setting has to be made there
        config = nonres_module.luigi.configuration.get_config()
        self.set_card("allow_no_background: true\n")
        self.task(fx.si.NonResonantLimitsTask)
        self.assertEqual(
            config.get("CreateWorkspace", "custom_args", None),
            nonres_module.NO_BACKGROUND_ARGS,
        )
        self.set_card()
        nonres_module._no_background_owner.clear()
        self.task(fx.si.NonResonantLimitsTask)
        self.assertIsNone(config.get("CreateWorkspace", "custom_args", None))

    def test_cards_disagreeing_on_no_background_are_refused(self):
        nonres_module._no_background_owner["another_card"] = True
        with self.assertRaises(ValueError) as raised:
            self.task(fx.si.NonResonantLimitsTask)
        self.assertIn("run these cards separately", str(raised.exception))

    def test_a_quantile_dhi_left_nan(self):
        with self.assertRaises(RuntimeError) as raised:
            self.run_limits(nan=("limit_p2",))
        self.assertIn("expected 97.5%: not computed", str(raised.exception))
        self.set_card("allow_incomplete_limits: true\n")
        _, _, _, result = self.run_limits(nan=("limit_p2",))
        self.assertEqual(set(result["limits"]["combined"]["expected"].values()), {None})

    def test_two_top_level_datacards_raise(self):
        with self.assertRaises(RuntimeError) as raised:
            self.run_limits(extra_cards=("datacard_stale.txt",))
        self.assertIn("exactly one datacard", str(raised.exception))


#: (quantileExpected, limit) of a complete blinded fit, as parse_limits takes them
FULL = [(0.025, 1.0), (0.16, 2.0), (0.5, 3.0), (0.84, 4.0), (0.975, 5.0)]
EXPECTED = {"2.5": 1.0, "16": 2.0, "50": 3.0, "84": 4.0, "97.5": 5.0}
NONE = dict.fromkeys(EXPECTED)


class ParseLimits(unittest.TestCase):
    """parse_limits on [(quantileExpected, limit)] as combine writes them; no ROOT."""

    def parse(self, values, observed=False, tolerate=False):
        return nonres_module.parse_limits(values, observed, tolerate, "test")

    def test_a_complete_set(self):
        self.assertEqual(
            self.parse(FULL + [(-1.0, 3.5)], observed=True),
            {"expected": EXPECTED, "observed": 3.5},
        )
        self.assertEqual(self.parse(FULL), {"expected": EXPECTED, "observed": None})

    def test_an_incomplete_set_raises_unless_tolerated(self):
        partial = [(0.025, 3984.375)]
        with self.assertRaises(RuntimeError) as raised:
            self.parse(partial)
        self.assertIn("allow_incomplete_limits", str(raised.exception))
        # the entries left from an incomplete set are not limits either
        self.assertEqual(
            self.parse(partial, tolerate=True), {"expected": NONE, "observed": None}
        )

    def test_a_limit_at_the_search_cap_raises_unless_tolerated(self):
        cap = nonres_module.LIMIT_SEARCH_CAP
        capped = [(q, float(cap) if q == 0.5 else v) for q, v in FULL]
        with self.assertRaises(RuntimeError):
            self.parse(capped)
        self.assertEqual(
            self.parse(capped, tolerate=True), {"expected": NONE, "observed": None}
        )

    def test_a_missing_or_capped_observed_limit(self):
        with self.assertRaises(RuntimeError):
            self.parse(FULL, observed=True)
        self.assertEqual(
            self.parse(FULL, observed=True, tolerate=True),
            {"expected": EXPECTED, "observed": None},
        )
        capped = FULL + [(-1.0, float(nonres_module.LIMIT_SEARCH_CAP))]
        with self.assertRaises(RuntimeError):
            self.parse(capped, observed=True)


if __name__ == "__main__":
    unittest.main()
