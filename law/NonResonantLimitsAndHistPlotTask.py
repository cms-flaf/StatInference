import law
import luigi

from FLAF.Analysis.tasks import HistPlotTask

from .StatInferenceTask import StatInferenceTask
from .NonResonantLimitsTask import NonResonantLimitsTask


class NonResonantLimitsAndHistPlotTask(StatInferenceTask):
    """The limits of the non-resonant cards, and the plots of the histograms that went into
    them, from one `law run`: the non-resonant counterpart of ResonantLimitsAndHistPlotTask,
    and the task the integration pipeline runs for a non-resonant analysis.

    The plots are the cards' variables only. A card variable that the active histogram
    flavour does not have is refused when the task is constructed (see plot_variables).

    The limits are blinded, and so must be the plots of the cards' discriminants: a card
    variable that HistPlotTask would draw with data and no blinding is refused when the
    task is constructed (see check_blinding).

    Its output is a marker written once everything below it ran, so a version it finished
    is not looked at again: a later run of that version over more eras, or with more cards,
    builds and plots nothing new.
    Run HistPlotTask or NonResonantLimitsTask directly for that, or remove the marker first
    (`--remove-output 0,a,y`).
    """

    # Not a workflow itself. The parameter exists so that --workflow reaches the tasks
    # below that are -- law's req() only forwards parameters both tasks declare -- and
    # NO_STR leaves each of those at its own default.
    workflow = luigi.Parameter(default=law.parameter.NO_STR)

    check_card_eras = True

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # Built now rather than in requires(), so that a card it refuses, or a run in
        # which no card is of its kind, stops `law run` here (see check_card_eras).
        self.limits_task = NonResonantLimitsTask.req(self)
        self.plot_vars = self.plot_variables(
            [card for card in self.card_names() if self.is_nonresonant(card)]
        )
        self.check_blinding()

    def check_blinding(self):
        """Refuse a non-resonant card's variable that the HistPlots would draw with data
        and no blinding: its histograms.yaml entry has neither `blind` nor `blind_ranges`,
        and `plot_wantData_<variable>` is not false. The limits beside the plots are
        blinded; the plots of the same discriminant must not show what they hide. A
        variable without a histograms.yaml entry is not plotted with data either."""
        unblinded = set()
        for card in self.card_names():
            if not self.is_nonresonant(card):
                continue
            for variable in self.get_required_variables(card):
                for era in self.era:
                    setup = self.setup_for(era)
                    entry = setup.hists.get(variable)
                    if entry is None:
                        continue
                    if entry.get("blind") or "blind_ranges" in entry:
                        continue
                    want_data = setup.global_params.get(
                        f"plot_wantData_{variable}", True
                    )
                    if str(want_data).lower() != "true":
                        continue
                    unblinded.add((card, variable, era))
        if unblinded:
            raise ValueError(
                f"{self.get_task_family()}: the plots would show data on the unblinded "
                "discriminant of "
                + "; ".join(f"card {c}: {v} ({e})" for c, v, e in sorted(unblinded))
                + ". Set `blind` or `blind_ranges` for it in config/plot/histograms.yaml, "
                "or `plot_wantData_<variable>: false` in global.yaml"
            )

    def requires(self):
        # The histograms to plot are the ones the cards were built from, which live under
        # hists_version -- req() would otherwise copy this task's own version and schedule
        # a fresh production of them under it. One HistPlotTask over every era of --era,
        # which holds every real era behind the cards (and may hold more, plotted too),
        # restricted to the cards' variables.
        return [
            self.limits_task,
            HistPlotTask.req(
                self,
                version=self.input_hists_version,
                variables=self.plot_vars,
            ),
        ]

    def output(self):
        return self.local_target("dummy.txt")

    def run(self):
        self.output().touch()
