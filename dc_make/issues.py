"""Non-fatal problems met while building a datacard, collected per category and written as one
JSON file per parameter point next to the datacards.

Categories (each a list of records in the file, and a count in its "summary"):
- nominal_fallbacks: shape variations replaced by the nominal shape (not usable as a shape);
- negative_bins_rebalanced: nominal or varied shapes whose negative bins were set to zero and
  balanced against neighbouring bins in place;
- empty_nominals: nominal shapes accepted with a zero or negative integral;
- skipped_signals: signal processes left out of a bin for lack of a nominal shape;
- ignored_uncertainties: uncertainties dropped from a bin as below the lnN threshold;
- unused_uncertainties: configured uncertainties that reached no bin of the card.

No ROOT here: the staging of the law chain uses the file name, and the tests run without ROOT.
"""

import json
import math
import os

ISSUE_CATEGORIES = (
    "nominal_fallbacks",
    "negative_bins_rebalanced",
    "empty_nominals",
    "skipped_signals",
    "ignored_uncertainties",
    "unused_uncertainties",
)
ISSUES_FILE_PREFIX = "datacard_issues"


def issues_file_name(param_strs):
    """The issues file of a card built for these parameter points.

    Named after the parameter point when there is one, as the datacards of a mass point are:
    the law chain builds every mass point on its own and stages all of them into one
    directory, so a fixed name would collide there. A card with several (or no) parameter
    points gets the plain name.
    """
    # a model without parameters has the empty parameter point
    params = sorted({p for p in param_strs if p})
    suffix = f"_{params[0]}" if len(params) == 1 else ""
    return f"{ISSUES_FILE_PREFIX}{suffix}.json"


def fallback_reasons(solution, final_integral, process):
    """Why resolveOrRaiseNegativeBins did not accept a variation, from the solution of
    resolveNegativeBins and the integral after its balancing. Every reason that holds is
    listed."""
    if solution.non_finite_bins:
        return ["non_finite_bins"]
    if solution.has_zero_integral:
        return ["zero_integral"]
    if solution.has_negative_integral:
        return ["negative_integral"]
    reasons = []
    if solution.relevant_negative_bins:
        reasons.append("negative_bin_in_signal_bins")
    if solution.negative_bins - solution.negative_bins_within_error:
        reasons.append("negative_bin_beyond_n_sigma")
    if solution.negative_bins and not process.allow_negative_bins_within_error:
        reasons.append("negative_bin_not_allowed")
    if solution.donors_insufficient:
        reasons.append("negative_bins_exceed_donors")
    if solution.accepted and final_integral <= 0:
        reasons.append("zero_integral_after_balancing")
    return reasons


def _json_safe(value):
    """`value` with every non-finite float replaced by its name ("nan", "inf", "-inf"), so the
    file is standard JSON."""
    if isinstance(value, float) and not math.isfinite(value):
        return "nan" if math.isnan(value) else ("inf" if value > 0 else "-inf")
    if isinstance(value, dict):
        return {k: _json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(v) for v in value]
    return value


def _sort_key(key):
    return tuple("" if k is None else str(k) for k in key)


class DatacardIssues:
    def __init__(self):
        self._records = {category: {} for category in ISSUE_CATEGORIES}

    def add(self, category, key, record):
        """Record `record` under `key` once; False if the key was already recorded."""
        records = self._records[category]
        if key in records:
            return False
        records[key] = record
        return True

    def get(self, category, key):
        return self._records[category].get(key)

    def records(self, category):
        records = self._records[category]
        return [records[k] for k in sorted(records, key=_sort_key)]

    def summary(self):
        summary = {
            category: len(self._records[category]) for category in ISSUE_CATEGORIES
        }
        summary["nominal_fallbacks_with_events"] = sum(
            1
            for r in self._records["nominal_fallbacks"].values()
            if not (r["empty_nominal"] and r["empty_variation"])
        )
        return summary

    def write(self, output, param_strs):
        os.makedirs(output, exist_ok=True)
        path = os.path.join(output, issues_file_name(param_strs))
        content = {"summary": self.summary()}
        for category in ISSUE_CATEGORIES:
            content[category] = self.records(category)
        with open(path, "w") as f:
            json.dump(_json_safe(content), f, indent=1, allow_nan=False)
        return path
