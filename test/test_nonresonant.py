#!/usr/bin/env python3
"""Non-resonant cards: a model without parameters (`parameters: [ ]`), next to a resonant one.

On the scratch analysis of statinference_fixture, with global.yaml's StatInference `cards:`
holding the resonant card R (MX scan) and the non-resonant card N:

* CreateDatacardsTask has, after R's (card era, mass) branches, one branch per card era of N
  whose mass is None; N's datacards go to `Datacards/N/<era>`, without a mass directory, and
  each N branch reads N's one variable from each of its card era's sub-eras.
* ResonantLimitsTask leaves N out and NonResonantLimitsTask leaves R out; each refuses the
  other kind's card given with --card.
* A card whose model omits `parameters` raises instead of being read as non-resonant, and
  NonResonantLimitsTask refuses a card era named like its cross-era combination.
* read_limits records a limit combine did not compute as None, also the observed one, and
  raises on a file it cannot open or read (with ROOT only).
"""

import array
import importlib.util
import os
import shutil
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import statinference_fixture as fx  # noqa: E402

VERSION = "v_nonres"
HISTS_VERSION = "v_hists"

CARDS = (
    "cards:\n"
    "    R: config/Datacards/card.yaml\n"
    "    N: config/Datacards/card_nonres.yaml"
)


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

    def task(self, cls, eras=fx.ERAS, **kwargs):
        return cls(version=VERSION, era=eras, hists_version=HISTS_VERSION, **kwargs)

    def store(self, *path):
        return os.path.join(self.tmp, "store", "default", VERSION, *path)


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

    def test_the_other_kind_of_card_is_refused(self):
        for cls, card in (
            (fx.si.ResonantLimitsTask, "N"),
            (fx.si.NonResonantLimitsTask, "R"),
        ):
            with self.subTest(task=cls.__name__, card=card):
                with self.assertRaises(ValueError) as raised:
                    self.task(cls, card=card)
                self.assertIn(f"card '{card}'", str(raised.exception))


class MissingParameters(ScratchAnalysis):
    """A model without a `parameters` key is a configuration error, not non-resonant."""

    statinference = "config: config/Datacards/card_noparams.yaml"
    extra_files = {
        "config/Datacards/card_noparams.yaml": fx.NONRES_CARD.replace(
            "  parameters: [ ]\n", ""
        )
    }

    def test_raises(self):
        task = self.task(fx.si.CreateDatacardsTask)
        with self.assertRaises(ValueError) as raised:
            task.is_nonresonant()
        self.assertIn("parameters: [ ]", str(raised.exception))


class EraNamedCombined(ScratchAnalysis):
    """A card era may not take the name of NonResonantLimitsTask's cross-era combination."""

    statinference = "config: config/Datacards/card_combined.yaml"
    extra_files = {
        "config/Datacards/card_combined.yaml": fx.NONRES_CARD.replace(
            fx.GROUP, "combined"
        )
    }

    def test_raises(self):
        with self.assertRaises(ValueError) as raised:
            self.task(fx.si.NonResonantLimitsTask)
        self.assertIn("'combined'", str(raised.exception))


def _real_root():
    try:
        return importlib.util.find_spec("ROOT") is not None
    except (ImportError, ValueError):
        return False


@unittest.skipUnless(_real_root(), "needs ROOT")
class ReadLimits(unittest.TestCase):
    """read_limits on hand-made combine outputs (a `limit` tree of limit/quantileExpected)."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="statinference_limits_")

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def combine_output(self, name, pairs):
        import ROOT

        path = os.path.join(self.tmp, name)
        f = ROOT.TFile(path, "RECREATE")
        tree = ROOT.TTree("limit", "")
        limit = array.array("d", [0.0])
        quantile = array.array("f", [0.0])
        tree.Branch("limit", limit, "limit/D")
        tree.Branch("quantileExpected", quantile, "quantileExpected/F")
        for value, q in pairs:
            limit[0], quantile[0] = value, q
            tree.Fill()
        tree.Write()
        f.Close()
        return path

    def read(self, *args, **kwargs):
        return fx.si.NonResonantLimitsTask.read_limits(*args, **kwargs)

    def test_every_quantile(self):
        path = self.combine_output(
            "full.root",
            [(1, 0.025), (2, 0.16), (3, 0.5), (4, 0.84), (5, 0.975), (6, -1)],
        )
        self.assertEqual(
            self.read(path, observed=True),
            {
                "expected": {"2.5": 1, "16": 2, "50": 3, "84": 4, "97.5": 5},
                "observed": 6,
            },
        )

    def test_missing_ones_are_none(self):
        path = self.combine_output("partial.root", [(1, 0.025)])
        limits = self.read(path, observed=True)
        self.assertEqual(
            limits["expected"],
            {"2.5": 1, "16": None, "50": None, "84": None, "97.5": None},
        )
        self.assertIsNone(limits["observed"])

    def test_an_unreadable_file_raises(self):
        # recent PyROOT raises OSError itself for a missing file; read_limits raises
        # RuntimeError for one ROOT opens but cannot read
        with self.assertRaises((OSError, RuntimeError)):
            self.read(os.path.join(self.tmp, "absent.root"))
        corrupt = os.path.join(self.tmp, "corrupt.root")
        with open(corrupt, "w") as f:
            f.write("not a ROOT file")
        with self.assertRaises((OSError, RuntimeError)):
            self.read(corrupt)


if __name__ == "__main__":
    unittest.main()
