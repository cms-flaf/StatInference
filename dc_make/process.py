from ..common.param_parse import extractParameters, applyParameters, parameterListToDict


class Process:
    def __init__(
        self,
        name,
        hist_name,
        is_signal=False,
        is_data=False,
        is_asimov_data=False,
        scale=1,
        params=None,
        subprocesses=None,
        allow_zero_integral=False,
        allow_negative_bins_within_error=False,
        max_n_sigma_for_negative_bins=1,
        allow_negative_integral=False,
        channels=None,
        categories=None,
    ):
        self.name = name
        self.hist_name = hist_name
        self.is_signal = is_signal
        self.is_data = is_data
        self.is_asimov_data = is_asimov_data
        self.is_background = not (is_signal or is_data)
        self.scale = scale
        self.params = params
        self.subprocesses = subprocesses
        self.allow_zero_integral = allow_zero_integral
        self.allow_negative_bins_within_error = allow_negative_bins_within_error
        self.max_n_sigma_for_negative_bins = max_n_sigma_for_negative_bins
        self.allow_negative_integral = allow_negative_integral
        # Copied into fresh lists: a mutable default is shared by every Process built
        # without one, so appending to one process's list would edit them all.
        self.channels = list(channels or [])
        self.categories = list(categories or [])
        if is_data and is_signal:
            raise RuntimeError("Data and signal flags cannot be set simultaneously")
        if is_asimov_data and not is_data:
            raise RuntimeError("Asimov data flag can only be set for data processes")

        if is_signal:
            self.type = "signal"
        elif is_data:
            self.type = "data"
        else:
            self.type = "background"

    def appliesToCategory(self, category):
        """Whether this process contributes to `category`. Empty list = all of them.

        An entry matches its own name, or that name followed by a slice suffix, so
        "SR/boosted" covers SR/boosted_dnn0..3 without listing the slices: how many
        slices a category is cut into is a binning parameter, and the process list should
        not have to change when it does. The separator is required so that a plain
        prefix test cannot also swallow a sibling base category -- "SR/boosted" is not
        a statement about "SR/boosted2".
        """
        if not self.categories:
            return True
        return any(
            category == prefix or category.startswith(prefix + "_")
            for prefix in self.categories
        )

    def __str__(self):
        str_rep = (
            f"Process({self.name}, type={self.type}, subprocesses={self.subprocesses}"
        )
        if self.is_signal:
            str_rep += f", params={self.params}"
        str_rep += ")"
        return str_rep

    def hasCompatibleModelParams(self, model_params, param_dependent_bkg):
        if self.is_data or self.is_background:
            if model_params and not param_dependent_bkg:
                return False
            return True
        # None: the bin belongs to no model point. {} is the one point of a model without
        # parameters (non-resonant), which every signal of such a model matches.
        if model_params is None:
            return False
        for param, value in (self.params or {}).items():
            if model_params[param] != value:
                return False
        return True

    @staticmethod
    def fromConfig(entry, model):
        if type(entry) == str:
            return [Process(entry, entry)]
        if type(entry) != dict:
            raise RuntimeError("Invalid entry type")
        base_name = entry["process"]
        base_hist_name = entry.get("hist_name", base_name)
        is_signal = entry.get("is_signal", False)
        is_data = entry.get("is_data", False)
        is_asimov_data = entry.get("is_asimov_data", False)
        subprocesses = entry.get("subprocesses", [])
        scale = entry.get("scale", 1)
        allow_zero_integral = entry.get("allow_zero_integral", False)
        allow_negative_integral = entry.get("allow_negative_integral", False)
        allow_negative_bins_within_error = entry.get(
            "allow_negative_bins_within_error", False
        )
        max_n_sigma_for_negative_bins = entry.get("max_n_sigma_for_negative_bins", 1)
        channels = entry.get("channels", [])
        categories = entry.get("categories", [])
        if type(scale) == str:
            scale = eval(scale)
        if "param_values" not in entry:
            if is_signal and len(model.parameters) > 0:
                raise RuntimeError("Signal process must have parameter values")
            # return [ Process(base_name, base_hist_name, is_signal=is_signal, is_data=is_data, is_asimov_data=is_asimov_data,scale=scale,subprocesses=subprocesses,  allow_zero_integral=allow_zero_integral, allow_negative_bins_within_error=allow_negative_bins_within_error, max_n_sigma_for_negative_bins=max_n_sigma_for_negative_bins, allow_negative_integral=allow_negative_integral )]
            return [
                Process(
                    base_name,
                    base_hist_name,
                    is_signal=is_signal,
                    is_data=is_data,
                    is_asimov_data=is_asimov_data,
                    scale=scale,
                    subprocesses=subprocesses,
                    allow_zero_integral=allow_zero_integral,
                    allow_negative_bins_within_error=allow_negative_bins_within_error,
                    max_n_sigma_for_negative_bins=max_n_sigma_for_negative_bins,
                    allow_negative_integral=allow_negative_integral,
                    channels=channels,
                    categories=categories,
                    # A signal of a model without parameters is that model's one point,
                    # {}: with None it would match no parameter bin, and every
                    # uncertainty would skip it (hasCompatibleModelParams).
                    params={} if is_signal else None,
                )
            ]

        parameters = model.parameters if is_signal else extractParameters(base_name)
        param_values = entry["param_values"]
        if type(param_values) != list or len(param_values) == 0:
            raise RuntimeError("Invalid parameter values")
        processes = []
        for param_entry in param_values:
            param_dict = parameterListToDict(parameters, param_entry)
            name = applyParameters(base_name, param_dict)
            hist_name = applyParameters(base_hist_name, param_dict)
            # processes.append(Process(name, hist_name, is_signal=is_signal, is_data=is_data, is_asimov_data=is_asimov_data,scale=scale,subprocesses=subprocesses,  allow_zero_integral=allow_zero_integral, allow_negative_bins_within_error=allow_negative_bins_within_error, max_n_sigma_for_negative_bins=max_n_sigma_for_negative_bins, allow_negative_integral=allow_negative_integral, params=param_dict))
            processes.append(
                Process(
                    name,
                    hist_name,
                    is_signal=is_signal,
                    is_data=is_data,
                    is_asimov_data=is_asimov_data,
                    scale=scale,
                    subprocesses=subprocesses,
                    allow_zero_integral=allow_zero_integral,
                    allow_negative_bins_within_error=allow_negative_bins_within_error,
                    max_n_sigma_for_negative_bins=max_n_sigma_for_negative_bins,
                    allow_negative_integral=allow_negative_integral,
                    params=param_dict,
                    channels=channels,
                    categories=categories,
                )
            )
        return processes
