from textwrap import dedent

import numpy as np
import pandas as pd
import pytest

import pybmds
from pybmds.constants import PriorClass
from pybmds.datasets import NestedDichotomousDataset
from pybmds.models import nested_dichotomous
from pybmds.plotting import nested_dichotomous as nested_plotting


class TestNestedLogistic:
    def test_param_names(self, nd_dataset, nd_dataset4):
        assert nd_dataset.num_dose_groups == 3
        assert nd_dataset4.num_dose_groups == 4

        model = nested_dichotomous.NestedLogistic(nd_dataset)
        names = model.get_param_names()
        assert names == ["a", "b", "theta1", "theta2", "rho", "phi1", "phi2", "phi3"]

        model = nested_dichotomous.NestedLogistic(nd_dataset4)
        names = model.get_param_names()
        assert names == ["a", "b", "theta1", "theta2", "rho", "phi1", "phi2", "phi3", "phi4"]

    def test_model_priors(self, nd_dataset):
        m = nested_dichotomous.NestedLogistic(dataset=nd_dataset)
        expected = dedent(
            """
        ╒═════════════╤═══════════╤═══════╤════════╕
        │ Parameter   │   Initial │   Min │    Max │
        ╞═════════════╪═══════════╪═══════╪════════╡
        │ a           │         0 │     0 │  1     │
        │ b           │         0 │   -18 │ 18     │
        │ theta1      │         0 │     0 │  1     │
        │ theta2      │         0 │   -18 │ 18     │
        │ rho         │         1 │     1 │ 18     │
        │ phi1        │         0 │     0 │  1e+06 │
        │ phi2        │         0 │     0 │  1e+06 │
        │ phi3        │         0 │     0 │  1e+06 │
        ╘═════════════╧═══════════╧═══════╧════════╛
        """
        )
        assert m.priors_tbl() == expected.strip()

        # check overrides
        m.settings.priors.update("a", initial_value=1, min_value=1, max_value=2)
        m.settings.priors.update("phi2", initial_value=5, min_value=5, max_value=6)
        expected = dedent(
            """
        ╒═════════════╤═══════════╤═══════╤════════╕
        │ Parameter   │   Initial │   Min │    Max │
        ╞═════════════╪═══════════╪═══════╪════════╡
        │ a           │         1 │     1 │  2     │
        │ b           │         0 │   -18 │ 18     │
        │ theta1      │         0 │     0 │  1     │
        │ theta2      │         0 │   -18 │ 18     │
        │ rho         │         1 │     1 │ 18     │
        │ phi1        │         0 │     0 │  1e+06 │
        │ phi2        │         5 │     5 │  6     │
        │ phi3        │         0 │     0 │  1e+06 │
        ╘═════════════╧═══════════╧═══════╧════════╛
        """
        )
        assert m.priors_tbl() == expected.strip()

        # check prior classes
        m = nested_dichotomous.NestedLogistic(
            dataset=nd_dataset, settings=dict(priors=PriorClass.frequentist_restricted)
        )
        assert m.settings.priors.get_prior("rho").min_value == 1
        m = nested_dichotomous.NestedLogistic(
            dataset=nd_dataset, settings=dict(priors=PriorClass.frequentist_unrestricted)
        )
        assert m.settings.priors.get_prior("rho").min_value == 0

    def test_execute(self, nd_dataset4):
        # Seed the goodness-of-fit bootstrap.
        analysis = nested_dichotomous.NestedLogistic(nd_dataset4, settings=dict(bootstrap_seed=1))
        result = analysis.execute()
        assert result.has_completed is True
        assert result.bmd == pytest.approx(6.137091, abs=0.005)
        assert result.bmdl == pytest.approx(4.567958, abs=0.005)
        assert result.bmdu == pytest.approx(9.205636, abs=0.005)
        text = analysis.text()
        assert len(text) > 0

    def test_float_inputs(self, nd_dataset4):
        # add floating point inputs instead of integer values
        nd_dataset4.litter_ns[0] += 0.25
        nd_dataset4.incidences[0] += 0.25
        nd_dataset4.litter_covariates[0] += 0.25
        analysis = nested_dichotomous.NestedLogistic(nd_dataset4, settings=dict(bootstrap_seed=1))
        result = analysis.execute()
        assert result.has_completed is True
        assert result.bmd > 0

    def test_count_all_parameters_on_boundary(self, nd_dataset4):
        # simulate a very linear dataset
        ds = NestedDichotomousDataset(
            doses=np.repeat([1, 2, 3, 4], 5).tolist(),
            litter_ns=(np.ones(20) * 5).tolist(),
            incidences=np.repeat([1, 2, 3, 4], 5).tolist(),
            litter_covariates=np.repeat([1, 2, 3, 4], 5).tolist(),
        )
        penalized = nested_dichotomous.NestedLogistic(
            ds, settings=dict(count_all_parameters_on_boundary=True)
        )
        penalized.execute()
        unpenalized = nested_dichotomous.NestedLogistic(
            ds, settings=dict(count_all_parameters_on_boundary=False)
        )
        unpenalized.execute()

        assert np.allclose(
            penalized.results.parameters,
            unpenalized.results.parameters,
        )
        assert np.isclose(
            penalized.results.aic - 8,  # 4 dose groups; 4 parameters penalized
            unpenalized.results.aic,
        )


class TestNctr:
    def test_param_names(self, nd_dataset, nd_dataset4):
        assert nd_dataset.num_dose_groups == 3
        assert nd_dataset4.num_dose_groups == 4

        model = nested_dichotomous.Nctr(nd_dataset)
        names = model.get_param_names()
        assert names == ["a", "b", "theta1", "theta2", "rho", "phi1", "phi2", "phi3"]

        model = nested_dichotomous.Nctr(nd_dataset4)
        names = model.get_param_names()
        assert names == ["a", "b", "theta1", "theta2", "rho", "phi1", "phi2", "phi3", "phi4"]

    def test_model_priors(self, nd_dataset):
        m = nested_dichotomous.Nctr(dataset=nd_dataset)
        expected = dedent(
            """
        ╒═════════════╤═══════════╤═══════════╤═════════╕
        │ Parameter   │   Initial │       Min │     Max │
        ╞═════════════╪═══════════╪═══════════╪═════════╡
        │ a           │  0        │  0        │ 18      │
        │ b           │  0        │  0        │ 18      │
        │ theta1      │ -0.142857 │ -0.142857 │ -0.0625 │
        │ theta2      │ -0.142857 │ -0.142857 │ -0.0625 │
        │ rho         │  1        │  1        │ 18      │
        │ phi1        │  0        │  0        │  1e+08  │
        │ phi2        │  0        │  0        │  1e+08  │
        │ phi3        │  0        │  0        │  1e+08  │
        ╘═════════════╧═══════════╧═══════════╧═════════╛
        """
        )
        assert m.priors_tbl() == expected.strip()

        # check overrides
        m.settings.priors.update("a", initial_value=1, min_value=1, max_value=2)
        m.settings.priors.update("phi2", initial_value=5, min_value=5, max_value=6)
        expected = dedent(
            """
        ╒═════════════╤═══════════╤═══════════╤═════════╕
        │ Parameter   │   Initial │       Min │     Max │
        ╞═════════════╪═══════════╪═══════════╪═════════╡
        │ a           │  1        │  1        │  2      │
        │ b           │  0        │  0        │ 18      │
        │ theta1      │ -0.142857 │ -0.142857 │ -0.0625 │
        │ theta2      │ -0.142857 │ -0.142857 │ -0.0625 │
        │ rho         │  1        │  1        │ 18      │
        │ phi1        │  0        │  0        │  1e+08  │
        │ phi2        │  5        │  5        │  6      │
        │ phi3        │  0        │  0        │  1e+08  │
        ╘═════════════╧═══════════╧═══════════╧═════════╛
        """
        )
        assert m.priors_tbl() == expected.strip()

        # check prior classes
        m = nested_dichotomous.Nctr(
            dataset=nd_dataset, settings=dict(priors=PriorClass.frequentist_restricted)
        )
        assert m.settings.priors.get_prior("rho").min_value == 1
        m = nested_dichotomous.Nctr(
            dataset=nd_dataset, settings=dict(priors=PriorClass.frequentist_unrestricted)
        )
        assert m.settings.priors.get_prior("rho").min_value == 0

    def test_execute(self, nd_dataset4):
        # Seed the goodness-of-fit bootstrap.
        analysis = nested_dichotomous.Nctr(nd_dataset4, settings=dict(bootstrap_seed=1))
        result = analysis.execute()
        assert result.has_completed is True
        assert result.bmd == pytest.approx(7.876428, abs=0.005)
        assert result.bmdl == pytest.approx(3.938221, abs=0.005)
        # The below assertion will be addressed with BMDS-499
        # assert result.bmdu == pytest.approx(11.81464, abs=0.005)
        text = analysis.text()
        assert len(text) > 0


class TestSession:
    def test_dose_litter_response_plot_custom_model_name(self, nd_dataset4, monkeypatch):
        model_names = ["Researcher's model", "Default model"]
        plot_data = pd.DataFrame(
            {
                "model_name": model_names,
                "dose": [0, 0],
                "litter_final": [2, 2],
                "obs_count": [3, 4],
                "obs_ci_lower_count": [2, 3],
                "obs_ci_upper_count": [4, 5],
                "est_count": [3.5, 4.5],
            }
        )
        monkeypatch.setattr(nested_plotting, "dose_litter_response_data", lambda session: plot_data)

        figure = nested_plotting.dose_litter_response_plot(pybmds.Session(dataset=nd_dataset4))

        (axis,) = figure.get_axes()
        assert [line.get_ydata().tolist() for line in axis.lines if line.get_marker() == "."] == [
            [3.5],
            [4.5],
        ]

    @pytest.mark.mpl_image_compare
    def test_dose_litter_response_plot(self, nd_dataset4):
        session = pybmds.Session(dataset=nd_dataset4)
        for settings in [
            {"litter_specific_covariate": 1, "intralitter_correlation": 1},
            {"litter_specific_covariate": 1, "intralitter_correlation": 0},
            {"litter_specific_covariate": 0, "intralitter_correlation": 1},
            {"litter_specific_covariate": 0, "intralitter_correlation": 0},
        ]:
            session.add_default_models(settings=settings)
        session.execute()
        return nested_plotting.dose_litter_response_plot(session)
