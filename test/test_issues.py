#!/usr/bin/env python3
"""The parts of dc_make/issues.py that need no ROOT: the name of the issues file and the reasons
given for a variation replaced by the nominal. The issues of real histograms and of a whole
datacard run are in test_datacard_issues.py."""

import os
import sys
import types
import unittest

sys.path.insert(
    0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
)

from StatInference.dc_make.issues import (  # noqa: E402
    fallback_reasons,
    issues_file_name,
)


class TestFileName(unittest.TestCase):
    def test_one_parameter_point_names_the_file(self):
        self.assertEqual(
            issues_file_name(["MX_300", "MX_300"]), "datacard_issues_MX_300.json"
        )

    def test_no_single_parameter_point_gives_the_plain_name(self):
        # no signal, a model without parameters (paramStr gives ""), several points
        for param_strs in ([], [""], ["", ""], ["MX_300", "MX_400"]):
            self.assertEqual(
                issues_file_name(param_strs), "datacard_issues.json", param_strs
            )


class TestFallbackReasons(unittest.TestCase):
    """Every reason, from a stand-in solution: zero_integral_after_balancing cannot come out
    of a real histogram (the balancing keeps the integral, which was positive)."""

    def reasons(self, process_allows=True, final_integral=1.0, **fields):
        solution = types.SimpleNamespace(
            accepted=False,
            has_zero_integral=False,
            has_negative_integral=False,
            negative_bins=set(),
            negative_bins_within_error=set(),
            relevant_negative_bins=set(),
            non_finite_bins=set(),
            donors_insufficient=False,
        )
        for name, value in fields.items():
            setattr(solution, name, value)
        process = types.SimpleNamespace(allow_negative_bins_within_error=process_allows)
        return fallback_reasons(solution, final_integral, process)

    def test_every_reason(self):
        self.assertEqual(self.reasons(non_finite_bins={2}), ["non_finite_bins"])
        self.assertEqual(self.reasons(has_zero_integral=True), ["zero_integral"])
        self.assertEqual(
            self.reasons(has_negative_integral=True), ["negative_integral"]
        )
        self.assertEqual(
            self.reasons(
                negative_bins={1, 3},
                negative_bins_within_error={3},
                relevant_negative_bins={3},
                donors_insufficient=True,
                process_allows=False,
            ),
            [
                "negative_bin_in_signal_bins",
                "negative_bin_beyond_n_sigma",
                "negative_bin_not_allowed",
                "negative_bins_exceed_donors",
            ],
        )
        self.assertEqual(
            self.reasons(accepted=True, final_integral=0.0),
            ["zero_integral_after_balancing"],
        )


if __name__ == "__main__":
    unittest.main()
