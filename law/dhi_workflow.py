"""--workflow for the dhi tasks the StatInference tasks run.

The fits are dhi workflows (ResonantLimits: one branch per mass; PullsAndImpacts: one per
parameter), but they are not reached through req(), so a task's --workflow does not reach
them by itself: ResonantLimitsTask builds MergeResonantLimits directly, and the plot tasks
run dhi in a `law run` subprocess. These two functions carry it there, so that
`--workflow local` (the integration CI) fits locally and `--workflow htcondor` sends the fits
to HTCondor like the FLAF tasks. Without --workflow nothing is set and dhi keeps its own
default. A `--ResonantLimits-workflow` / `--PullsAndImpacts-workflow` given explicitly on the
command line still wins: luigi ranks the command line above the configuration.
"""

import os

import law
import luigi

# the dhi workflows behind the limits and the impacts
DHI_WORKFLOW_TASKS = ("ResonantLimits", "PullsAndImpacts")


def _given(workflow):
    return workflow not in (None, "", law.NO_STR)


def dhi_workflow_args(workflow):
    """The `law run` arguments that give the dhi workflows `workflow` (none if not given)."""
    if not _given(workflow):
        return []
    args = []
    for task in DHI_WORKFLOW_TASKS:
        args += [f"--{task}-workflow", str(workflow)]
    return args


def set_dhi_workflow(workflow, tasks=DHI_WORKFLOW_TASKS):
    """Give the dhi workflows `tasks` built in this process `workflow` (nothing if not
    given), through luigi's configuration -- what `[luigi_ResonantLimits] workflow: ...` in
    law.cfg does.
    """
    if not _given(workflow):
        return
    for task in tasks:
        set_dhi_option(task, "workflow", str(workflow))


def set_dhi_option(task, name, value):
    """Set parameter `name` of the dhi task family `task` built in this process to `value`
    through luigi's configuration, or remove a value set before when `value` is None. For a
    task built inside dhi, out of reach of req()."""
    config = luigi.configuration.get_config()
    if value is None:
        if config.has_section(task) and config.has_option(task, name):
            config.remove_option(task, name)
        return
    if not config.has_section(task):
        config.add_section(task)
    config.set(task, name, str(value))


def ensure_combine_src(environ=None):
    """Set COMBINE_SRC to FLAF's standalone combine ($FLAF_COMBINE_PATH) when neither
    CMSSW_BASE nor COMBINE_SRC is set, and return what it is then (None if it stays unset).

    dhi's HH models always build combine's SMHiggsBuilder, which finds its Higgs data
    tables (data/lhc-hxswg) through one of the two and raises without them; FLAF's
    environment exports neither for its own combine. Set in the process that schedules,
    before luigi forks its workers, so every dhi command started from this `law run`
    inherits it. It does not reach dhi jobs on HTCondor, which set up their own environment.
    """
    environ = os.environ if environ is None else environ
    if environ.get("CMSSW_BASE") or environ.get("COMBINE_SRC"):
        return environ.get("COMBINE_SRC")
    combine = environ.get("FLAF_COMBINE_PATH")
    if not combine or not os.path.isdir(os.path.join(combine, "data", "lhc-hxswg")):
        return None
    environ["COMBINE_SRC"] = combine
    return combine
