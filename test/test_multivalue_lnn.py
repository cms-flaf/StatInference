#!/usr/bin/env python3
"""Multi-value lnN uncertainties (dc_make/uncertainty.py, hasMultipleValues): each sub-entry's
scope matches as every other scope does, an exact name or a ^regex, so a per-mass signal
(GluGluToRadion_bbWW_2L_300) can be named without listing every mass. Pure Python: runs without
ROOT and CombineHarvester too."""

import importlib.util
import os
import sys
import unittest
from unittest import mock

sys.path.insert(
    0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
)

# dc_make.uncertainty imports ROOT and CombineHarvester at module level, and the scope matching
# uses neither: where one is missing, a stand-in is registered for this import alone. The module
# that was imported with it goes too, so that no other test gets it.
_stubs = {
    name: mock.MagicMock()
    for package, names in {
        "ROOT": ["ROOT"],
        "CombineHarvester": [
            "CombineHarvester",
            "CombineHarvester.CombineTools",
            "CombineHarvester.CombineTools.ch",
        ],
    }.items()
    if importlib.util.find_spec(package) is None
    for name in names
}
sys.modules.update(_stubs)
try:
    from StatInference.dc_make.uncertainty import (  # noqa: E402
        MultiValueLnNUncertainty,
        Uncertainty,
        UncertaintyScale,
    )
finally:
    for _name in _stubs:
        del sys.modules[_name]
    if _stubs:
        sys.modules.pop("StatInference.dc_make.uncertainty", None)

BR_HWW = {
    "name": "BR_hww",
    "type": "lnN",
    "hasMultipleValues": True,
    "value": [
        {"processes": ["^GluGluToRadion_bbWW_2L_"], "value": [-0.0144, 0.0145]},
        {"processes": ["^GluGluToRadion_bbWW_1L_"], "value": [-0.0151, 0.0152]},
    ],
}

LUMI = {
    "name": "lumi",
    "type": "lnN",
    "hasMultipleValues": True,
    "value": [
        {"eras": ["Run3_2022", "Run3_2022EE"], "value": 0.0138},
        {"eras": ["^Run3_2023"], "value": 0.0017},
    ],
}

BY_REGION = {
    "name": "by_region",
    "type": "lnN",
    "hasMultipleValues": True,
    "value": [
        {"channels": ["eE"], "categories": ["SR_res2b"], "value": 0.01},
        {"channels": ["^e"], "categories": ["^SR_"], "value": 0.02},
        {"channels": ["muMu"], "value": 0.03},
        {"categories": ["^TT_CR"], "value": 0.04},
    ],
}


def down_up(v):
    return v[UncertaintyScale.Down], v[UncertaintyScale.Up]


class MultiValueScope(unittest.TestCase):
    def test_regex_processes(self):
        unc = Uncertainty.fromConfig(BR_HWW)
        self.assertIsInstance(unc, MultiValueLnNUncertainty)
        get = unc.getUncertaintyForProcess
        self.assertEqual(
            down_up(get("GluGluToRadion_bbWW_2L_300", "Run3_2022")), (-0.0144, 0.0145)
        )
        self.assertEqual(
            down_up(get("GluGluToRadion_bbWW_1L_1000", "Run3_2023")), (-0.0151, 0.0152)
        )
        self.assertIsNone(get("GluGluToRadion_bbTauTau_300", "Run3_2022"))
        # a regex anchors at the start only: the pattern is a prefix
        self.assertIsNone(get("xGluGluToRadion_bbWW_2L_300", "Run3_2022"))

    def test_exact_names_unchanged(self):
        unc = Uncertainty.fromConfig(LUMI)
        get = unc.getUncertaintyForProcess
        self.assertEqual(get("TT", "Run3_2022EE"), 0.0138)
        self.assertEqual(get("TT", "Run3_2023BPix"), 0.0017)
        self.assertIsNone(get("TT", "Run3_2022E"))
        # no era given: the first entry, as before
        self.assertEqual(get("TT"), 0.0138)

    def test_channels_and_categories(self):
        unc = Uncertainty.fromConfig(BY_REGION)

        def get(channel, category):
            return unc.getUncertaintyForProcess("TT", "Run3_2022", channel, category)

        # exact names; both fields have to match
        self.assertEqual(get("eE", "SR_res2b"), 0.01)
        self.assertEqual(get("muMu", "SR_res2b"), 0.03)
        # an exact name is not a prefix: the ^regex entry takes these
        self.assertEqual(get("eE", "SR_res2b_low"), 0.02)
        self.assertEqual(get("eMu", "SR_boosted"), 0.02)
        # each field alone
        self.assertEqual(get("eMu", "TT_CR_res2b"), 0.04)
        self.assertIsNone(get("eMu", "DY_CR_res2b"))
        # a regex anchors at the start only
        self.assertIsNone(get("tauE", "SR_boosted"))


if __name__ == "__main__":
    unittest.main()
