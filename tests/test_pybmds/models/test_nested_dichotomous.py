from textwrap import dedent

import numpy as np
import pandas as pd
import pytest

import pybmds
from pybmds.constants import BMDS_BLANK_VALUE, PriorClass
from pybmds.datasets import NestedDichotomousDataset
from pybmds.models import nested_dichotomous
from pybmds.plotting import nested_dichotomous as nested_plotting
from pybmds.types.nested_dichotomous import (
    IntralitterCorrelation,
    LitterSpecificCovariate,
    RiskType,
)


@pytest.mark.parametrize("model", [nested_dichotomous.NestedLogistic, nested_dichotomous.Nctr])
def test_nested_full_fit_preserves_steep_response(model):
    # Nested_datasets.csv case 4. Resetting the slope gave a BMD of 4.89e13.
    # fmt: off
    dataset = NestedDichotomousDataset(
        doses=[0] * 13 + [1] * 11 + [3] * 13 + [5] * 17,
        litter_ns=[
            17, 14, 9, 10, 12, 10, 10, 11, 10, 6, 7, 7, 15,
            14, 10, 13, 12, 11, 12, 14, 15, 12, 11, 12,
            12, 14, 12, 11, 13, 13, 12, 11, 12, 14, 9, 12, 9,
            17, 13, 10, 12, 10, 8, 10, 4, 9, 9, 6, 4, 7, 13, 10, 13, 11,
        ],
        incidences=[
            3, 2, 2, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2,
            2, 2, 2, 2, 2, 2, 2, 3, 2, 3, 2,
            4, 2, 4, 2, 3, 2, 2, 2, 2, 2, 2, 2, 2,
            17, 9, 8, 12, 10, 8, 10, 4, 6, 9, 5, 4, 7, 3, 7, 10, 4,
        ],
        litter_covariates=[
            31.9, 29.2, 25.3, 26.3, 26.7, 27.8, 25.7, 27.5, 28.9, 27.4, 27.1, 26.0, 30.2,
            28.9, 26.4, 24.9, 24.2, 26.9, 24.2, 26.9, 28.1, 30.6, 26.1, 29.3,
            31.1, 28.1, 24.3, 25.6, 25.3, 27.0, 26.8, 26.7, 26.3, 26.8, 26.7, 26.8, 30.9,
            30.1, 26.2, 25.6, 24.9, 25.5, 26.1, 25.7, 26.8, 28.1, 27.4, 25.2, 26.4, 26.0, 26.2, 27.5, 28.6, 25.5,
        ],
    )
    # fmt: on
    settings = dict(
        bmr_type=RiskType.AddedRisk,
        bmr=0.1,
        bootstrap_seed=417,
        intralitter_correlation=IntralitterCorrelation.Estimate,
    )
    reduced = model(
        dataset, settings=dict(settings, litter_specific_covariate=LitterSpecificCovariate.Unused)
    ).execute()
    full = model(
        dataset,
        settings=dict(settings, litter_specific_covariate=LitterSpecificCovariate.OverallMean),
    ).execute()
    assert reduced.has_completed and full.has_completed
    assert full.ll >= reduced.ll - 1e-8
    assert 0 < full.bmdl < full.bmd < full.bmdu
    assert 3 < full.bmd < 5


@pytest.mark.parametrize(
    "model, limits",
    [
        (nested_dichotomous.NestedLogistic, (236.755411, 590.914242)),
        (nested_dichotomous.Nctr, (237.036440, 573.525060)),
    ],
)
def test_nested_profile_crossings(model, limits):
    # Case 6 collapses to three binomial groups without litter effects.
    # Independently profiling background and power gives these 95% limits.
    sizes = [88] * 4 + [89, 89, 90, 90] + [75, 76, 76, 76]
    dataset = NestedDichotomousDataset(
        doses=[0] * 4 + [100] * 4 + [250] * 4,
        litter_ns=sizes,
        incidences=[2] * 4 + [4, 4, 4, 5] + [7, 7, 7, 8],
        litter_covariates=sizes,
    )
    settings = dict(
        bmr=0.1,
        bootstrap_seed=1,
        bootstrap_iterations=10,
        litter_specific_covariate=LitterSpecificCovariate.Unused,
        intralitter_correlation=IntralitterCorrelation.Zero,
    )
    result = model(dataset, settings=settings).execute()
    assert result.has_completed
    assert (result.bmdl, result.bmdu) == pytest.approx(limits, abs=0.005)


def w4b_dataset(max_dose):
    # W4b weak-response example
    sizes = [10, 13, 9, 12, 11, 14, 8, 12, 10, 13, 9, 11, 12, 10, 14, 9, 13, 11]
    return NestedDichotomousDataset(
        doses=[0] * 6 + [max_dose / 5] * 6 + [max_dose] * 6,
        litter_ns=sizes,
        litter_covariates=sizes,
        incidences=[0, 0, 1, 0, 0, 2, 1, 3, 0, 2, 4, 1, 2, 5, 1, 6, 3, 4],
    )


@pytest.mark.parametrize(
    "doses, counts, logistic_limits, nctr_limits, bootstrap_p",
    [
        (
            [0, 1, 2],
            [1, 3, 8],
            (0.528932, 0.770063, 1.035002),
            (0.436237, 0.714071, 1.042618),
            0.8884,
        ),
        (
            [0, 10, 100],
            [1, 2, 9],
            (4.755453, 9.368696, 80.868729),
            (4.146100, 9.160300, 85.400335),
            0.7066,
        ),
    ],
)
@pytest.mark.parametrize("model", [nested_dichotomous.NestedLogistic, nested_dichotomous.Nctr])
def test_nested_binomial_references(
    model, doses, counts, logistic_limits, nctr_limits, bootstrap_p
):
    # NB8: without covariates or correlation, three free parameters fit the
    # three group proportions exactly. Each group has five litters of ten.
    observed = [count + delta for count in counts for delta in (-1, -1, 0, 1, 1)]
    dataset = NestedDichotomousDataset(
        doses=np.repeat(doses, 5).tolist(),
        litter_ns=[10] * 15,
        litter_covariates=[10] * 15,
        incidences=observed,
    )
    settings = dict(
        bmr=0.1,
        bootstrap_seed=1,
        bootstrap_n=3,
        bootstrap_iterations=1000,
        litter_specific_covariate=LitterSpecificCovariate.Unused,
        intralitter_correlation=IntralitterCorrelation.Zero,
    )
    result = model(dataset, settings=settings).execute()
    assert result.has_completed

    # Solve for the power and dose coefficient using the two positive doses.
    rates = np.array(counts) / 10
    extra = (rates[1:] - rates[0]) / (1 - rates[0])
    logistic = model is nested_dichotomous.NestedLogistic
    effect = extra / (1 - extra) if logistic else -np.log1p(-extra)
    power = np.log(effect[1] / effect[0]) / np.log(doses[2] / doses[1])
    coefficient = effect[0] / doses[1] ** power
    a = rates[0] if logistic else -np.log1p(-rates[0])
    b = np.log(coefficient) if logistic else coefficient
    assert result.parameters == pytest.approx([a, b, 0, 0, power, 0, 0, 0], rel=1e-4, abs=1e-6)
    # Independent SciPy binomial profiles at a 1.352772 log-likelihood drop.
    limits = logistic_limits if logistic else nctr_limits
    assert (result.bmdl, result.bmd, result.bmdu) == pytest.approx(limits, abs=0.005)

    p = np.repeat(rates, 5)
    y = np.array(observed)
    ll = np.sum(y * np.log(p) + (10 - y) * np.log1p(-p))
    assert result.ll == pytest.approx(ll, abs=1e-5)
    assert result.aic == pytest.approx(2 * 3 - 2 * ll, abs=1e-5)
    assert result.litter.estimated_probabilities == pytest.approx(p, abs=1e-5)
    chi_squared = np.sum((y - 10 * p) ** 2 / (10 * p * (1 - p)))
    assert result.chi_squared == pytest.approx(chi_squared, abs=0.001)
    # NumPy binomial simulation (seed 42, 100,000 replicates). Allow Monte
    # Carlo variation in the 3,000 combined BMDS replicates.
    assert result.bootstrap.p_value[-1] == pytest.approx(bootstrap_p, abs=0.04)


class TestNestedLogistic:
    @pytest.mark.parametrize("risk", [RiskType.ExtraRisk, RiskType.AddedRisk])
    def test_dose_units(self, risk):
        settings = dict(bmr=0.1, bmr_type=risk, bootstrap_seed=1, bootstrap_iterations=10)
        reference = nested_dichotomous.NestedLogistic(w4b_dataset(1), settings=settings).execute()
        assert reference.has_completed
        assert 0 < reference.bmdl < reference.bmd < reference.bmdu
        for scale in (10, 100, 1000):
            dataset = w4b_dataset(scale)
            result = nested_dichotomous.NestedLogistic(dataset, settings=settings).execute()
            assert result.has_completed
            assert result.ll == pytest.approx(reference.ll)
            assert result.aic == pytest.approx(reference.aic)
            assert result.chi_squared == pytest.approx(reference.chi_squared)
            assert result.bounded == reference.bounded
            assert result.litter.estimated_probabilities == pytest.approx(
                reference.litter.estimated_probabilities
            )
            assert result.litter.dose == pytest.approx(dataset.doses)
            assert result.reduced.dose == pytest.approx([0, scale / 5, scale])
            assert result.bmdl == pytest.approx(reference.bmdl * scale)
            assert result.bmd == pytest.approx(reference.bmd * scale)
            assert result.bmdu == pytest.approx(reference.bmdu * scale)
            expected = reference.parameters.copy()
            expected[1] -= expected[4] * np.log(scale)
            assert result.parameters == pytest.approx(expected)

    def test_dose_units_without_background_or_covariate(self):
        settings = dict(
            bmr=0.1,
            estimate_background=False,
            litter_specific_covariate=LitterSpecificCovariate.Unused,
            intralitter_correlation=IntralitterCorrelation.Zero,
            bootstrap_seed=1,
            bootstrap_iterations=10,
        )
        # At zero background, added and extra risk define the same benchmark.
        extra = nested_dichotomous.NestedLogistic(
            w4b_dataset(1), settings=dict(settings, bmr_type=RiskType.ExtraRisk)
        ).execute()
        added = nested_dichotomous.NestedLogistic(
            w4b_dataset(100), settings=dict(settings, bmr_type=RiskType.AddedRisk)
        ).execute()
        assert 0 < extra.bmdl < extra.bmd < extra.bmdu
        assert [added.bmdl, added.bmd, added.bmdu] == pytest.approx(
            [100 * extra.bmdl, 100 * extra.bmd, 100 * extra.bmdu]
        )

    def test_custom_beta_bounds_in_original_units(self):
        model = nested_dichotomous.NestedLogistic(
            w4b_dataset(100), settings=dict(bootstrap_seed=1, bootstrap_iterations=10)
        )
        model.settings.priors.update("b", initial_value=-4.5, min_value=-5, max_value=-4)
        result = model.execute()
        assert result.has_completed
        assert -5 <= result.parameters[1] <= -4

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
        assert result.bmd == pytest.approx(6.134767, abs=0.005)
        assert result.bmdl == pytest.approx(4.567964, abs=0.005)
        # Independent beta-binomial profile at a 1.352772 drop from the fitted LL.
        assert result.bmdu == pytest.approx(14.92184, abs=0.005)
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
        assert (result.bmdl, result.bmd, result.bmdu) == pytest.approx(
            (4.572279, 6.143959, 14.959072), abs=0.005
        )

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
        # The four intralitter correlations are at zero. Other parameters can
        # vary along the ridge because the litter covariate equals the dose.
        assert unpenalized.results.parameters[5:] == pytest.approx([0.0] * 4, abs=1e-6)
        assert all(unpenalized.results.bounded[5:])
        assert penalized.results.bounded == unpenalized.results.bounded
        assert penalized.results.aic - unpenalized.results.aic == pytest.approx(
            2 * sum(unpenalized.results.bounded)
        )


class TestNctr:
    @pytest.mark.parametrize("max_dose", [1, 10, 100, 1000])
    def test_dose_units(self, max_dose):
        settings = dict(bmr=0.1, bootstrap_seed=1, bootstrap_iterations=10)
        result = nested_dichotomous.Nctr(w4b_dataset(max_dose), settings=settings).execute()
        assert result.has_completed
        scale = 100 / max_dose
        assert result.bmdl * scale == pytest.approx(16.08961, abs=0.005)
        assert result.bmd * scale == pytest.approx(23.400, abs=0.005)
        # Independent constrained fits reach the target LL drop at power 18.
        assert result.bmdu * scale == pytest.approx(94.77379, abs=0.005)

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
        assert result.bmdl == pytest.approx(6.190368, abs=0.005)
        # Independent beta-binomial profile at a 1.352772 drop from the fitted LL.
        assert result.bmdu == pytest.approx(15.14670, abs=0.005)
        text = analysis.text()
        assert len(text) > 0


@pytest.mark.parametrize(
    "model_class, expected_bmdu",
    [(nested_dichotomous.Nctr, 26.33202), (nested_dichotomous.NestedLogistic, 25.02705)],
)
def test_upper_bound_at_ten_percent_extra_risk(nd_dataset4, model_class, expected_bmdu):
    # Refit the constrained beta-binomial likelihood independently with SciPy SLSQP
    # and solve LL(D) = fitted LL - 1.352772. Both roots require expanding past 1.5 BMD.
    result = model_class(nd_dataset4, settings=dict(bmr=0.1, bootstrap_seed=1)).execute()
    assert result.has_completed
    assert result.bmdu == pytest.approx(expected_bmdu, abs=0.005)


@pytest.mark.parametrize(
    "model_class", [nested_dichotomous.Nctr, nested_dichotomous.NestedLogistic]
)
def test_unbracketed_upper_bound_is_missing(model_class):
    # The response is too shallow to exclude a flat fit at 95% confidence.
    sizes = [10, 13, 9, 12, 11, 14, 8, 12, 10, 13, 9, 11, 12, 10, 14, 9, 13, 11]
    dataset = NestedDichotomousDataset(
        doses=[0] * 6 + [20] * 6 + [100] * 6,
        litter_ns=sizes,
        litter_covariates=sizes,
        incidences=[1] * 6 + [1, 1, 1, 1, 2, 2] + [1, 1, 1, 2, 2, 2],
    )
    settings = dict(
        bmr=0.1,
        bootstrap_seed=1,
        bootstrap_iterations=10,
        litter_specific_covariate=LitterSpecificCovariate.Unused,
        intralitter_correlation=IntralitterCorrelation.Zero,
    )
    result = model_class(dataset, settings=settings).execute()
    assert result.has_completed
    assert 0 < result.bmdl < result.bmd
    assert result.bmdu == BMDS_BLANK_VALUE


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
