#!/usr/bin/env python3
"""The datacard maker reports the non-fatal problems it meets in one JSON file per parameter
point, datacard_issues_<param>.json, next to the datacards (dc_make/issues.py).

The main case: resolveOrRaiseNegativeBins puts the nominal shape in place of a variation that
cannot be made into a valid histogram (negative bins beyond the process's tolerance, a zero or
negative integral, non-finite bins). Each case must be printed and listed once, with every
reason that holds; a variation that is accepted must not be listed, and the shapes that enter
the card must not change. The other categories: shapes whose negative bins were rebalanced,
nominal shapes accepted with a zero integral, signals skipped for lack of a shape, uncertainties
ignored below the lnN threshold, and uncertainties that reached no bin.

Two synthetic runs:
- CHILD calls getShape directly, one input per reason. The signal sits in bin 3, so that is the
  only signal bin (signalFractionForRelevantBins 0.2). TT tolerates negative bins within 2
  sigma, ST tolerates none.
- FULL_CHILD runs createDatacards on a small card (CombineHarvester mocked where it is not
  installed), for how each uncertainty entered the card and the categories filled there.

The parts without ROOT (file name, reasons) are tested in test_issues.py.

Needs ROOT: run inside an analysis environment (source env.sh).
"""

import json
import os
import subprocess
import sys
import tempfile
import unittest

import pytest

pytestmark = pytest.mark.needs_root

statinference_repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
checkout_parent = os.path.dirname(statinference_repo)

CARD = """
analysis: test
type: resonant
model:
  parameters: [ MX ]
  param_dependent_bkg: true
  input_file_pattern: ${ERA}_${MX}.root
signalFractionForRelevantBins: 0.2
eras: [ Run3_Early ]
era_groups:
  Run3_Early: [ Run3_2022, Run3_2023 ]
channels: [ eE ]
categories: [ SR ]
processes:
  - process: data_obs
    is_data: true
    is_asimov_data: true
  - process: Signal_${MX}
    param_values: [ 300 ]
    is_signal: true
  - process: TT
    allow_negative_bins_within_error: true
    max_n_sigma_for_negative_bins: 2
  - process: ST
  - process: VV
    allow_zero_integral: true
uncertainties:
  - name: u_ok
    type: shape
  - name: u_zero
    type: shape
  - name: u_negint
    type: shape
  - name: u_sigbin
    type: shape
  - name: u_nsigma
    type: shape
  - name: u_donors
    type: shape
  - name: u_nan
    type: shape
  - name: u_rebal
    type: shape
  - name: u_notallowed
    type: shape
  - name: u_mig
    type: shape
  - name: u_2023
    type: shape
    eras: [ Run3_2023 ]
"""

PRELUDE = """
import importlib.util, json, os, sys
from unittest import mock
sys.path.insert(0, sys.argv[1])
import ROOT
if importlib.util.find_spec("CombineHarvester") is None:
    for name in ("CombineHarvester", "CombineHarvester.CombineTools", "CombineHarvester.CombineTools.ch"):
        sys.modules[name] = mock.MagicMock()
from StatInference.dc_make.maker import DatacardMaker
from StatInference.dc_make.uncertainty import UncertaintyScale

def write_input(path, entries):
    f = ROOT.TFile(path, "RECREATE")
    for (channel, category), hists in entries.items():
        f.mkdir(channel, "", True).mkdir(category, "", True).cd()
        for name, (contents, errors) in hists.items():
            h = ROOT.TH1D(name, name, len(contents), 0.0, 1.0)
            for i, content in enumerate(contents, 1):
                h.SetBinContent(i, content)
                h.SetBinError(i, errors[i - 1] if errors else 0.1 * abs(content))
            h.Write()
    f.Close()
"""

CHILD = PRELUDE + """
nominal = [40, 30, 20, 10]
nan = float("nan")
shapes = {
    "Signal_300": ([1, 1, 16, 1], None),
    "TT": (nominal, None),
    "TT_u_ok_Up": ([44, 32, 21, 11], None),
    "TT_u_ok_Down": ([36, 28, 19, 9], None),
    "TT_u_zero_Up": ([0, 0, 0, 0], None),
    "TT_u_zero_Down": ([36, 28, 19, 9], None),
    "TT_u_negint_Up": ([-40, -30, 10, 5], None),
    "TT_u_negint_Down": ([36, 28, 19, 9], None),
    # bin 3 (signal) negative, within its error: not accepted in a signal bin
    "TT_u_sigbin_Up": ([44, 32, -1, 11], [1, 1, 2, 1]),
    "TT_u_sigbin_Down": ([36, 28, 19, 9], None),
    # bin 1 (no signal) negative by 5 sigma: beyond TT's 2 sigma
    "TT_u_nsigma_Up": ([44, 32, 21, 11], None),
    "TT_u_nsigma_Down": ([-5, 28, 19, 9], [1, 1, 1, 1]),
    # bin 1 negative by 50 sigma, and more than bins 2 and 4 (the donors) hold: both reasons
    "TT_u_donors_Up": ([-50, 10, 60, 10], [1, 1, 1, 1]),
    "TT_u_donors_Down": ([36, 28, 19, 9], None),
    # a NaN bin
    "TT_u_nan_Up": ([nan, 32, 21, 11], None),
    "TT_u_nan_Down": ([36, 28, 19, 9], None),
    # bin 1 negative within 2 sigma: accepted, rebalanced against bin 2
    "TT_u_rebal_Up": ([-1, 32, 21, 11], [1, 1, 1, 1]),
    "TT_u_rebal_Down": ([36, 28, 19, 9], None),
    # ST tolerates no negative bin, even within its error
    "ST": ([10, 10, 10, 10], None),
    "ST_u_notallowed_Up": ([-0.5, 10, 10, 10], [1, 1, 1, 1]),
    "ST_u_notallowed_Down": ([10, 10, 10, 10], None),
    # no events in the bin: recorded, without a warning
    "VV": ([0, 0, 0, 0], None),
    "VV_u_zero_Up": ([0, 0, 0, 0], None),
    "VV_u_zero_Down": ([0, 0, 0, 0], None),
    # no events in the nominal, but the variation is not empty: warned
    "VV_u_mig_Up": ([-2, 0, 0, 0], None),
    "VV_u_mig_Down": ([0, 0, 0, 0], None),
}
shapes_2023 = {
    # only in the era the nuisance is scoped to; the 2022 part enters at its nominal
    "TT_u_2023_Up": ([0, 0, 0, 0], None),
    "TT_u_2023_Down": ([-200, -150, -100, -50], None),
}

tmp, out = sys.argv[2], sys.argv[3]
write_input(os.path.join(tmp, "Run3_2022_300.root"), {("eE", "SR"): shapes})
write_input(os.path.join(tmp, "Run3_2023_300.root"), {("eE", "SR"): dict(shapes, **shapes_2023)})
maker = DatacardMaker(os.path.join(tmp, "card.yaml"), tmp)
tt, st, signal = maker.processes["TT"], maker.processes["ST"], maker.processes["Signal_300"]
era, ch, cat = "Run3_2022", "eE", "SR"

# The signal shapes the negative-bin check consults, read first as createDatacards does.
maker.getShape(signal, era, ch, cat, signal.params)
maker.getShape(signal, "Run3_2023", ch, cat, signal.params)
contents = {}
for unc in ("u_ok", "u_zero", "u_negint", "u_sigbin", "u_nsigma", "u_donors", "u_nan", "u_rebal"):
    for scale in UncertaintyScale:
        # twice: the second call must not add a second entry
        for _ in range(2):
            h = maker.getShape(tt, era, ch, cat, signal.params, unc, scale.name)
        contents[f"{unc}_{scale.name}"] = [h.GetBinContent(n) for n in range(1, 5)]
for scale in UncertaintyScale:
    for _ in range(2):
        h = maker.getShape(tt, "Run3_Early", ch, cat, signal.params, "u_2023", scale.name)
    contents[f"u_2023_meta_{scale.name}"] = [h.GetBinContent(n) for n in range(1, 5)]
for scale in UncertaintyScale:
    maker.getShape(st, era, ch, cat, signal.params, "u_notallowed", scale.name)
vv = maker.processes["VV"]
maker.getShape(vv, era, ch, cat, signal.params)
for unc in ("u_zero", "u_mig"):
    for scale in UncertaintyScale:
        maker.getShape(vv, era, ch, cat, signal.params, unc, scale.name)
maker.writeIssues(out)
for f in maker.input_files.values():
    f.Close()
print(json.dumps(contents))
"""

FULL_CARD = """
analysis: test
type: resonant
model:
  parameters: [ MX ]
  param_dependent_bkg: true
  input_file_pattern: ${ERA}_${MX}.root
signalFractionForRelevantBins: 0.2
eras: [ Run3_2022 ]
channels: [ eE ]
categories: [ SR, CR ]
processes:
  - process: data_obs
    is_data: true
    is_asimov_data: true
  - process: Signal_${MX}
    param_values: [ 300 ]
    is_signal: true
  - process: TT
    allow_negative_bins_within_error: true
    max_n_sigma_for_negative_bins: 2
uncertainties:
  # a shape whose Up direction is zero: replaced by the nominal, kept as a shape
  - name: u_shape
    type: shape
    processes: [ TT ]
  # a flat 0.01% effect: lnN below the threshold, ignored
  - name: u_tiny
    type: auto
    processes: [ TT ]
  # a flat 10% effect: lnN
  - name: u_flat
    type: auto
    processes: [ TT ]
  # matches no process
  - name: u_never
    type: lnN
    value: 0.1
    processes: [ NoSuchProcess ]
"""

FULL_CHILD = PRELUDE + """
tt = [40, 30, 20, 10]
sr = {
    "Signal_300": ([1, 1, 16, 1], None),
    "data_obs": (tt, None),
    "TT": (tt, None),
    "TT_u_shape_Up": ([0, 0, 0, 0], None),
    "TT_u_shape_Down": ([36, 28, 19, 9], None),
    "TT_u_tiny_Up": ([v * 1.0001 for v in tt], None),
    "TT_u_tiny_Down": ([v * 0.9999 for v in tt], None),
    "TT_u_flat_Up": ([v * 1.1 for v in tt], None),
    "TT_u_flat_Down": ([v * 0.9 for v in tt], None),
}
# no signal in the CR
cr = {k: v for k, v in sr.items() if not k.startswith("Signal")}
tmp, out = sys.argv[2], sys.argv[3]
write_input(os.path.join(tmp, "Run3_2022_300.root"), {("eE", "SR"): sr, ("eE", "CR"): cr})
maker = DatacardMaker(os.path.join(tmp, "card.yaml"), tmp)
if isinstance(maker.cb, mock.MagicMock):
    # the mock has to remember the uncertainties added to it, as CombineHarvester does
    added = []
    selection = mock.MagicMock()
    selection.AddSyst.side_effect = lambda cb, name, *args: added.append(name)
    maker.cbCopy = lambda *args: selection
    maker.cb.syst_name_set.side_effect = lambda: set(added)
maker.createDatacards(out)
"""


def run_child(child, card):
    tmp = tempfile.TemporaryDirectory()
    out = os.path.join(tmp.name, "out")
    with open(os.path.join(tmp.name, "card.yaml"), "w") as f:
        f.write(card)
    result = subprocess.run(
        [sys.executable, "-c", child, checkout_parent, tmp.name, out],
        capture_output=True,
        text=True,
        # FLAF's HistHelper, which the binner imports, includes its header from here
        env=dict(os.environ, ANALYSIS_PATH=checkout_parent),
    )
    assert result.returncode == 0, result.stdout + result.stderr
    return tmp, out, result.stdout


def load_strict(path):
    def no_constant(name):
        raise ValueError(f"non-standard JSON constant {name}")

    with open(path) as f:
        return json.load(f, parse_constant=no_constant)


class TestNominalFallbacks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp, out, cls.stdout = run_child(CHILD, CARD)
        cls.contents = json.loads(cls.stdout.strip().splitlines()[-1])
        cls.files = sorted(os.listdir(out))
        cls.issues = load_strict(os.path.join(out, "datacard_issues_MX_300.json"))
        cls.records = cls.issues["nominal_fallbacks"]
        cls.by_key = {
            (r["era"], r["uncertainty"], r["direction"]): r
            for r in cls.records
            if r["process"] == "TT"
        }

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def record(self, process, unc, direction):
        (r,) = [
            r
            for r in self.records
            if (r["process"], r["uncertainty"], r["direction"])
            == (process, unc, direction)
        ]
        return r

    def test_one_file_named_after_the_parameter_point(self):
        self.assertEqual(self.files, ["datacard_issues_MX_300.json"])

    def test_each_case_is_listed_once(self):
        self.assertEqual(
            sorted(self.by_key),
            [
                ("Run3_2022", "u_donors", "Up"),
                ("Run3_2022", "u_nan", "Up"),
                ("Run3_2022", "u_negint", "Up"),
                ("Run3_2022", "u_nsigma", "Down"),
                ("Run3_2022", "u_sigbin", "Up"),
                ("Run3_2022", "u_zero", "Up"),
                ("Run3_Early", "u_2023", "Down"),
            ],
        )
        # ST u_notallowed Up, VV u_zero Up and Down, VV u_mig Up and Down
        self.assertEqual(len(self.records), len(self.by_key) + 5)
        self.assertEqual(self.issues["summary"]["nominal_fallbacks"], 12)

    def test_the_reasons(self):
        reasons = {k[1:]: r["reasons"] for k, r in self.by_key.items()}
        self.assertEqual(reasons[("u_zero", "Up")], ["zero_integral"])
        self.assertEqual(reasons[("u_negint", "Up")], ["negative_integral"])
        self.assertEqual(reasons[("u_sigbin", "Up")], ["negative_bin_in_signal_bins"])
        self.assertEqual(reasons[("u_nsigma", "Down")], ["negative_bin_beyond_n_sigma"])
        self.assertEqual(
            reasons[("u_donors", "Up")],
            ["negative_bin_beyond_n_sigma", "negative_bins_exceed_donors"],
        )
        self.assertEqual(reasons[("u_nan", "Up")], ["non_finite_bins"])
        self.assertEqual(reasons[("u_2023", "Down")], ["negative_integral"])
        self.assertEqual(
            self.record("ST", "u_notallowed", "Up")["reasons"],
            ["negative_bin_not_allowed"],
        )

    def test_the_record(self):
        r = self.by_key[("Run3_2022", "u_nsigma", "Down")]
        self.assertEqual(
            (r["process"], r["channel"], r["category"]), ("TT", "eE", "SR")
        )
        self.assertEqual(r["bin"], "Run3_2022_test_eE_SR")
        self.assertEqual(r["param"], "MX_300")
        self.assertEqual(r["nominal_integral"], 100)
        self.assertEqual(r["variation_integral"], 51)
        self.assertEqual(r["negative_bins"], [1])
        self.assertEqual(r["signal_bins"], [3])
        self.assertEqual(r["variation_bins"], [-5, 28, 19, 9])
        self.assertEqual(r["nominal_bins"], [40, 30, 20, 10])
        # getShape alone does not decide how the uncertainty enters the card
        self.assertIsNone(r["treatment"])

    def test_non_finite_values_are_written_as_strings(self):
        r = self.by_key[("Run3_2022", "u_nan", "Up")]
        self.assertEqual(r["non_finite_bins"], [1])
        self.assertEqual(r["variation_integral"], "nan")
        self.assertEqual(r["variation_bins"][0], "nan")

    def test_a_scoped_sum_is_checked_as_the_sum(self):
        # 2022 nominal + 2023 Up (all zero) is positive: accepted, not listed
        self.assertNotIn(("Run3_Early", "u_2023", "Up"), self.by_key)
        self.assertEqual(self.contents["u_2023_meta_Up"], [40, 30, 20, 10])
        r = self.by_key[("Run3_Early", "u_2023", "Down")]
        self.assertEqual(r["variation_bins"], [-160, -120, -80, -40])

    def test_the_shapes_are_unchanged(self):
        nominal = [40, 30, 20, 10]
        for name in (
            "u_zero_Up",
            "u_negint_Up",
            "u_sigbin_Up",
            "u_nsigma_Down",
            "u_donors_Up",
            "u_nan_Up",
        ):
            self.assertEqual(self.contents[name], nominal, name)
        self.assertEqual(self.contents["u_2023_meta_Down"], [80, 60, 40, 20])
        self.assertEqual(self.contents["u_ok_Up"], [44, 32, 21, 11])
        self.assertEqual(self.contents["u_rebal_Up"], [0, 31, 21, 11])

    def test_rebalanced_shapes_are_listed(self):
        (r,) = self.issues["negative_bins_rebalanced"]
        self.assertEqual((r["process"], r["uncertainty"]), ("TT", "u_rebal"))
        self.assertEqual(r["direction"], "Up")
        self.assertEqual(r["negative_bins"], [1])
        self.assertEqual(r["changed_bins"], [1, 2])
        self.assertEqual(r["bins_after"], [0, 31, 21, 11])

    def test_an_empty_nominal_is_listed(self):
        (r,) = self.issues["empty_nominals"]
        self.assertEqual(
            (r["process"], r["era"], r["integral"]), ("VV", "Run3_2022", 0)
        )

    def test_empty_nominal_and_variation_are_told_apart(self):
        zero = self.record("VV", "u_zero", "Up")
        self.assertTrue(zero["empty_nominal"] and zero["empty_variation"])
        mig = self.record("VV", "u_mig", "Up")
        self.assertTrue(mig["empty_nominal"])
        self.assertFalse(mig["empty_variation"])
        self.assertEqual(self.issues["summary"]["nominal_fallbacks_with_events"], 9)

    def test_a_warning_is_printed(self):
        # one per case with events; none where nominal and variation are both empty
        self.assertEqual(self.stdout.count("is replaced by the nominal shape"), 9)
        self.assertNotIn("u_zero Up of VV", self.stdout)
        self.assertIn("u_mig Up of VV", self.stdout)
        self.assertIn(
            "12 shape variation(s) replaced by the nominal shape (9 with events, 3 of "
            "processes with no events in the bin)",
            self.stdout,
        )


class TestCreateDatacards(unittest.TestCase):
    """The issues of a whole createDatacards run, including how each uncertainty entered."""

    @classmethod
    def setUpClass(cls):
        cls.tmp, out, cls.stdout = run_child(FULL_CHILD, FULL_CARD)
        cls.issues = load_strict(os.path.join(out, "datacard_issues_MX_300.json"))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_the_fallback_says_how_the_uncertainty_entered(self):
        (r,) = self.issues["nominal_fallbacks"]
        self.assertEqual(
            (r["process"], r["category"], r["uncertainty"], r["direction"]),
            ("TT", "SR", "u_shape", "Up"),
        )
        self.assertEqual(r["treatment"], "shape")

    def test_ignored_uncertainties_are_listed(self):
        ignored = {
            (r["process"], r["category"], r["uncertainty"])
            for r in self.issues["ignored_uncertainties"]
        }
        self.assertIn(("TT", "SR", "u_tiny"), ignored)
        self.assertNotIn(("TT", "SR", "u_flat"), ignored)

    def test_a_signal_without_a_shape_is_listed(self):
        skipped = {
            (r["process"], r["category"]) for r in self.issues["skipped_signals"]
        }
        self.assertEqual(skipped, {("Signal_300", "CR")})

    def test_an_uncertainty_reaching_no_bin_is_listed(self):
        unused = {r["uncertainty"] for r in self.issues["unused_uncertainties"]}
        # u_tiny is ignored in every bin; u_shape and u_flat are in the card
        self.assertEqual(unused, {"u_never", "u_tiny"})

    def test_the_summary_counts_every_category(self):
        summary = self.issues["summary"]
        for category in (
            "nominal_fallbacks",
            "negative_bins_rebalanced",
            "empty_nominals",
            "skipped_signals",
            "ignored_uncertainties",
            "unused_uncertainties",
        ):
            self.assertEqual(summary[category], len(self.issues[category]), category)


NEGATIVE_INTEGRAL_CARD = """
analysis: test
type: resonant
model:
  parameters: [ MX ]
  param_dependent_bkg: true
  input_file_pattern: ${ERA}_${MX}.root
signalFractionForRelevantBins: 0.2
eras: [ Run3_2022 ]
channels: [ eE ]
categories: [ SR ]
processes:
  - process: data_obs
    is_data: true
    is_asimov_data: true
  - process: Signal_${MX}
    param_values: [ 300 ]
    is_signal: true
  - process: QCD
    allow_negative_bins_within_error: true
    max_n_sigma_for_negative_bins: 100
    allow_negative_integral: true
uncertainties: [ ]
"""

NEGATIVE_INTEGRAL_CHILD = PRELUDE + """
shapes = {
    "Signal_300": ([1, 1, 16, 1], None),
    "QCD": ([-30, 5, 4, 1], [50, 5, 5, 5]),
}
tmp, out = sys.argv[2], sys.argv[3]
write_input(os.path.join(tmp, "Run3_2022_300.root"), {("eE", "SR"): shapes})
maker = DatacardMaker(os.path.join(tmp, "card.yaml"), tmp)
signal, qcd = maker.processes["Signal_300"], maker.processes["QCD"]
maker.getShape(signal, "Run3_2022", "eE", "SR", signal.params)
h = maker.getShape(qcd, "Run3_2022", "eE", "SR", signal.params)
maker.writeIssues(out)
for f in maker.input_files.values():
    f.Close()
print(json.dumps([h.GetBinContent(n) for n in range(0, 6)]))
"""


class TestNegativeIntegralNominal(unittest.TestCase):
    """A nominal accepted with a negative integral (allow_negative_integral) enters its bin
    empty, and is listed with the other empty nominals, with the integral it had."""

    @classmethod
    def setUpClass(cls):
        cls.tmp, out, cls.stdout = run_child(
            NEGATIVE_INTEGRAL_CHILD, NEGATIVE_INTEGRAL_CARD
        )
        cls.contents = json.loads(cls.stdout.strip().splitlines()[-1])
        cls.issues = load_strict(os.path.join(out, "datacard_issues_MX_300.json"))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_the_shape_is_emptied(self):
        self.assertEqual(self.contents, [0.0] * 6)
        self.assertIn("the process enters this bin empty", self.stdout)

    def test_it_is_listed_as_an_empty_nominal(self):
        (r,) = self.issues["empty_nominals"]
        self.assertEqual((r["process"], r["era"]), ("QCD", "Run3_2022"))
        self.assertAlmostEqual(r["integral"], -20.0)
        self.assertEqual(self.issues["summary"]["empty_nominals"], 1)


if __name__ == "__main__":
    unittest.main()
