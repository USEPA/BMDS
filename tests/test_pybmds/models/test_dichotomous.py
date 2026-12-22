import json

import numpy as np
import pytest
from scipy.stats import lognorm

import pybmds
from pybmds.constants import BMDS_BLANK_VALUE, PriorClass, PriorDistribution
from pybmds.models import dichotomous
from pybmds.models.dichotomous import Multistage, QuantalLinear
from pybmds.models.multi_tumor import MultistageCancer
from pybmds.types.dichotomous import DichotomousModelSettings, DichotomousRiskType
from pybmds.types.priors import ModelPriors, Prior


class TestBmdModelDichotomous:
    def test_logistic_negative_log_marginal_likelihood(self, ddataset2):
        model = dichotomous.Logistic(ddataset2, dict(priors=PriorClass.bayesian))
        result = model.execute()
        # Independently evaluate the binomial log likelihood and the normal and
        # lognormal priors on the standardized dose scale used during fitting.
        scale = max(ddataset2.doses)
        x = np.asarray(ddataset2.doses) / scale
        a, slope = result.parameters.values
        b = slope * scale
        eta = a + b * x
        n = np.asarray(ddataset2.ns)
        log_likelihood = np.sum(ddataset2.incidences * eta - n * np.logaddexp(0, eta))
        log_prior = -(a**2 + np.log(b) ** 2) / 8 - np.log(8 * np.pi * b)

        # Analytic negative log posterior Hessian, independent of the fitted covariance.
        p = 1 / (1 + np.exp(-eta))
        design = np.column_stack((np.ones_like(x), x))
        hessian = design.T @ np.diag(n * p * (1 - p)) @ design
        hessian += np.diag([0.25, (-0.75 - 0.25 * np.log(b)) / b**2])
        expected = (
            -log_likelihood - log_prior - np.log(2 * np.pi) + np.linalg.slogdet(hessian)[1] / 2
        )
        assert result.fit.bic_equiv == pytest.approx(expected, abs=1e-3)

    def test_get_param_names(self, ddataset2):
        # test normal model case
        model = dichotomous.Gamma(dataset=ddataset2)
        assert model.get_param_names() == ["g", "a", "b"]

        # test multistage
        model = dichotomous.Multistage(dataset=ddataset2)
        assert model.get_param_names() == ["g", "b1", "b2"]
        model = dichotomous.Multistage(dataset=ddataset2, settings=dict(degree=3))
        assert model.get_param_names() == ["g", "b1", "b2", "b3"]

    def test_default_prior_class(self, ddataset2):
        for Model, prior_class in [
            # restricted
            (dichotomous.DichotomousHill, PriorClass.frequentist_restricted),
            (dichotomous.Gamma, PriorClass.frequentist_restricted),
            (dichotomous.LogLogistic, PriorClass.frequentist_restricted),
            (dichotomous.LogLogistic, PriorClass.frequentist_restricted),
            (dichotomous.Multistage, PriorClass.frequentist_restricted),
            (dichotomous.Weibull, PriorClass.frequentist_restricted),
            # unrestricted
            (dichotomous.Logistic, PriorClass.frequentist_unrestricted),
            (dichotomous.LogProbit, PriorClass.frequentist_unrestricted),
            (dichotomous.Probit, PriorClass.frequentist_unrestricted),
            (dichotomous.QuantalLinear, PriorClass.frequentist_unrestricted),
        ]:
            assert Model(ddataset2).settings.priors.prior_class is prior_class

    def test_report(self, ddataset2):
        model = dichotomous.Gamma(dataset=ddataset2)
        text = model.text()
        assert "Gamma" in text
        assert "Model has not successfully executed; no results available." in text

        model.execute()
        text = model.text()
        assert "Gamma" in text
        assert "Goodness of Fit:" in text
        assert "Analysis of Deviance:" in text

    def test_standalone_loud(self, ddataset2):
        model = dichotomous.Logistic(
            dataset=ddataset2,
            settings={"priors": PriorClass.bayesian_loud, "samples": 1000, "burnin": 100},
        )

        result = model.execute()

        assert result is model.results
        assert model.has_results is True
        assert model.session is None
        assert result.bmd > 0
        assert "Model has not successfully executed" not in model.text()
        assert "Analysis of Deviance:" not in model.text()
        assert "Analysis of Deviance:" not in result.text(model.dataset, model.settings)
        probabilities = model.dr_curve(np.asarray(model.dataset.doses), result.parameters.values)
        assert result.gof.expected == pytest.approx(probabilities * np.asarray(model.dataset.ns))

    def test_probit_added_risk_bmdl(self, ddataset2):
        model = dichotomous.Probit(
            dataset=ddataset2, settings=dict(bmr_type=DichotomousRiskType.AddedRisk, bmr=0.1)
        )

        assert model.execute().bmdl == pytest.approx(58.669714, rel=0.005)

    def test_risk_type(self, ddataset2):
        # Allow for small differences in the calculated confidence limits.
        tolerance = 0.005

        # extra (default)
        model = dichotomous.Logistic(dataset=ddataset2)
        extra = model.execute()
        assert model.settings.bmr_type is DichotomousRiskType.ExtraRisk
        assert extra.bmd == pytest.approx(69.584, abs=tolerance)
        assert extra.bmdl == pytest.approx(61.194, abs=tolerance)
        assert extra.bmdu == pytest.approx(77.947, abs=tolerance)

        # added
        model = dichotomous.Logistic(dataset=ddataset2, settings=dict(bmr_type=0))
        added = model.execute()
        assert model.settings.bmr_type is DichotomousRiskType.AddedRisk
        assert added.bmd == pytest.approx(69.926, abs=tolerance)
        assert added.bmdl == pytest.approx(61.808, abs=tolerance)
        assert added.bmdu == pytest.approx(78.118, abs=tolerance)

    @pytest.mark.mpl_image_compare
    def test_dichotomous_plot(self, ddataset2):
        model = dichotomous.Logistic(dataset=ddataset2)
        model.execute()
        return model.plot(figsize=(5, 4))

    @pytest.mark.mpl_image_compare
    def test_dichotomous_plot_axlines(self, ddataset2):
        model = dichotomous.Logistic(dataset=ddataset2)
        model.execute()
        return model.plot(figsize=(5, 4), axlines=True)

    @pytest.mark.mpl_image_compare
    def test_dichotomous_cdf_plot(self, ddataset2):
        model = dichotomous.Logistic(dataset=ddataset2)
        model.execute()
        return model.cdf_plot()

    def test_count_all_parameters_on_boundary(self, ddataset):
        penalized = Multistage(ddataset, settings=dict(count_all_parameters_on_boundary=True))
        penalized.execute()
        unpenalized = Multistage(ddataset, settings=dict(count_all_parameters_on_boundary=False))
        unpenalized.execute()

        assert np.allclose(
            penalized.results.parameters.values,
            unpenalized.results.parameters.values,
        )
        assert np.isclose(
            penalized.results.fit.aic - 2,
            unpenalized.results.fit.aic,
        )


def test_dichotomous_models(ddataset2):
    # compare bmd, bmdl, bmdu, aic values
    for Model, bmd_values, aic in [
        (dichotomous.Logistic, [69.584, 61.193, 77.945], 364.0),
        (dichotomous.LogLogistic, [68.178, 59.795, 77.666], 365.0),
        (dichotomous.Probit, [66.883, 58.333, 75.368], 362.1),
        (dichotomous.LogProbit, [66.145, 58.681, 78.854], 366.3),
        (dichotomous.Gamma, [66.037, 57.639, 74.623], 361.6),
        (dichotomous.QuantalLinear, [17.679, 15.645, 20.062], 425.6),
        (dichotomous.Weibull, [64.26, 55.219, 72.815], 358.4),
        (dichotomous.DichotomousHill, [68.178, 59.795, 77.666], 364.0),
    ]:
        model = Model(ddataset2)
        result = model.execute()
        actual = [result.bmd, result.bmdl, result.bmdu]
        # for regenerating values
        # print(
        #     f"(dichotomous.{Model.__name__}, {np.round(actual, 3).tolist()}, {round(result.fit.aic, 1)})"
        # )
        assert pytest.approx(bmd_values, abs=0.5) == actual
        assert pytest.approx(aic, abs=3.0) == result.fit.aic


@pytest.mark.parametrize(
    "model,doses,ns,incidences,expected",
    [
        (dichotomous.Gamma, [0, 18.4, 27.8], [50, 49, 45], [2, 43, 40], [0.9356, 1.1776, 4.3718]),
        (
            dichotomous.LogProbit,
            [0, 93.33, 196.4, 403.4],
            [50] * 4,
            [1, 4, 8, 12],
            [158.9026, 222.8607, 359.7479],
        ),
    ],
)
def test_added_risk_profile_bounds(model, doses, ns, incidences, expected):
    dataset = pybmds.DichotomousDataset(doses=doses, ns=ns, incidences=incidences)
    settings = DichotomousModelSettings(
        priors=PriorClass.frequentist_restricted, bmr_type=DichotomousRiskType.AddedRisk, bmr=0.1
    )
    result = model(dataset, settings).execute()
    # Allow for interpolation of the profile at the 95% one-sided limits.
    assert [result.bmdl, result.bmd, result.bmdu] == pytest.approx(expected, rel=0.001)


def test_dichotomous_float_counts(ddataset3):
    # ensure float based data works
    for Model, bmd_values, aic in [
        (dichotomous.Logistic, [47.2, 30.7, 69.5], 49.2),
    ]:
        model = Model(ddataset3)
        result = model.execute()
        actual = [result.bmd, result.bmdl, result.bmdu]
        assert pytest.approx(bmd_values, abs=0.5) == actual
        assert pytest.approx(aic, abs=3.0) == result.fit.aic


def test_dichotomous_multistage(ddataset2):
    # compare bmd, bmdl, bmdu, aic values
    for degree, bmd_values, aic in [
        (1, [17.680, 15.645, 20.062], 425.6),
        (2, [48.016, 44.136, 51.240], 369.7),
        (3, [63.873, 52.260, 72.126], 358.5),
        (4, [63.871, 52.073, 72.725], 358.5),
    ]:
        settings = DichotomousModelSettings(degree=degree)
        model = dichotomous.Multistage(ddataset2, settings)
        result = model.execute()
        actual = [result.bmd, result.bmdl, result.bmdu]
        # for modifying values
        # print(f"({degree}, {np.round(actual, 3).tolist()}, {round(result.fit.aic, 1)})")
        assert pytest.approx(bmd_values, abs=0.5) == actual
        assert pytest.approx(aic, abs=5.0) == result.fit.aic


@pytest.mark.parametrize("background", [0.05, 0.4])
def test_dichotomous_hill_probability_standard_errors(background):
    doses = np.array([0, 0.1, 0.25, 0.5, 1, 2, 4, 8])
    probability = background + (1 - background) * 0.8 * doses**2 / (1 + doses**2)
    dataset = pybmds.DichotomousDataset(
        doses=doses, ns=[1000] * len(doses), incidences=np.round(1000 * probability)
    )
    result = dichotomous.DichotomousHill(dataset).execute()
    parameters = result.parameters
    assert result.has_completed
    assert not parameters.bounded[:2].any()
    estimates = parameters.values[:2]
    assert estimates == pytest.approx([background, 0.8], abs=0.01)
    expected_se = estimates * (1 - estimates) * np.sqrt(parameters.cov.diagonal()[:2])
    assert parameters.se[:2] == pytest.approx(expected_se)


def test_bayesian_multistage_gof_degrees_of_freedom():
    doses = np.linspace(0, 1, 9)
    probability = 0.07 - 0.93 * np.expm1(-0.4 * doses - 1.5 * doses**2)
    dataset = pybmds.DichotomousDataset(
        doses=doses, ns=[100] * len(doses), incidences=np.round(100 * probability)
    )
    model = dichotomous.Multistage(dataset, dict(priors=PriorClass.bayesian, degree=2))
    result = model.execute()
    assert result.has_completed

    background = result.parameters.values[0]
    fitted = result.gof.expected / np.asarray(dataset.ns)
    gradient = (1 - fitted[:, None]) * np.column_stack(
        (np.full_like(doses, background), doses, doses**2)
    )
    weights = np.asarray(dataset.ns) / (fitted * (1 - fitted))
    information = gradient.T @ (weights[:, None] * gradient)

    _, prior_mean, prior_sd, _, _ = np.asarray(model.get_priors_list()).T
    prior_variances = lognorm.var(s=prior_sd[1:], scale=np.exp(prior_mean[1:]))
    prior_information = np.diag(1 / np.r_[prior_sd[0] ** 2, prior_variances])
    model_df = np.trace(np.linalg.solve(information + prior_information, information))
    assert result.gof.df == pytest.approx(len(doses) - model_df)


def test_slope_factor(ddataset2):
    model = dichotomous.Multistage(ddataset2, settings=dict(degree=2))
    model.execute()
    assert model.results.slope_factor == BMDS_BLANK_VALUE
    assert "Slope Factor" not in model.text()

    model = dichotomous.Multistage(ddataset2, settings=dict(degree=2))
    model.execute(slope_factor=True)
    assert model.results.slope_factor > 0
    assert "Slope Factor" in model.text()


def test_dichotomous_session(ddataset2):
    session = pybmds.Session(dataset=ddataset2)
    session.add_default_models()
    session.execute()
    d = session.to_dict()
    # ensure json-serializable
    json.dumps(d)


def test_dichotomous_fit_parameters(ddataset2):
    # check fit parameters for dichotomous modeling
    model = dichotomous.Logistic(ddataset2)
    res = model.execute()
    # overall fit
    actual = [res.fit.loglikelihood, res.fit.aic, res.gof.p_value, res.gof.df, res.fit.chisq]
    assert actual == pytest.approx([-179.98, 363.96, 0.48, 3.0, 2.45], abs=0.01)
    # scaled residuals
    assert res.gof.residual == pytest.approx([-1.08, -0.42, 0.94, -0.14, -0.46], abs=0.01)
    # deviance
    assert res.deviance.deviance == pytest.approx([-9999.0, 3.57, 307.681], abs=0.01)
    assert res.deviance.df == pytest.approx([-9999, 3, 4])
    assert res.deviance.p_value == pytest.approx([-9999.0, 0.311, 0.0], abs=0.01)
    assert res.fit.loglikelihood == pytest.approx(res.deviance.ll[1])


def test_dichotomous_pvalue():
    ds = pybmds.datasets.DichotomousDataset(
        doses=[0, 10, 30, 100], ns=[20, 20, 20, 20], incidences=[0, 0, 8, 20]
    )
    m = dichotomous.Logistic(dataset=ds)
    m.execute()

    # fix case found in 2023.03 where if p_value is exactly one, would incorrectly return -9999
    assert m.results.gof.p_value == pytest.approx(1.0, abs=1e-3)


class TestMultistageCancer:
    def test_settings(self, ddataset2):
        default = json.loads(
            '{"prior_class": 1, "priors": [{"name": "g", "type": 0, "initial_value": -17.0, "stdev": 0.0, "min_value": -18.0, "max_value": 18.0}, {"name": "b1", "type": 0, "initial_value": 0.1, "stdev": 0.0, "min_value": 0.0, "max_value": 10000.0}, {"name": "bN", "type": 0, "initial_value": 0.1, "stdev": 0.0, "min_value": 0.0, "max_value": 10000.0}], "variance_priors": null, "overrides": null, "model_id": null}'
        )

        # default MultistageCancer use cancer prior
        model = MultistageCancer(ddataset2)
        assert model.settings.bmr == 0.1
        assert model.settings.priors.model_dump() == default

        # MultistageCancer w/ custom settings, but unspecified prior use cancer prior
        model = MultistageCancer(ddataset2, settings=dict(bmr=0.2))
        assert model.settings.bmr == 0.2
        assert model.settings.priors.model_dump() == default

        # MultistageCancer w/ DichotomousModelSettings is preserved
        base_model = Multistage(ddataset2)
        model = MultistageCancer(ddataset2, DichotomousModelSettings())
        assert model.settings.bmr == 0.1
        assert model.settings.priors.model_dump() != default
        assert model.settings.priors.model_dump() == base_model.settings.priors.model_dump()

        # MultistageCancer w/ custom settings is preserved
        custom = ModelPriors(
            prior_class=PriorClass.frequentist_restricted,
            priors=[
                Prior(
                    name="g",
                    type=PriorDistribution.Uniform,
                    initial_value=0,
                    stdev=0,
                    min_value=-1,
                    max_value=1,
                )
            ],
            variance_priors=None,
        )
        model = MultistageCancer(ddataset2, settings=dict(bmr=0.2, priors=custom))
        assert model.settings.bmr == 0.2
        assert model.settings.priors.model_dump() == custom.model_dump()


class TestQuantalLinear:
    def test_dr_curve(self, ddataset):
        # check that the background param if nonzero has a y value > 0 at zero dose
        model = QuantalLinear(dataset=ddataset)
        ys = model.dr_curve(doses=np.array([0]), params=(0.15, 0.2))
        assert np.allclose(ys, [0.15])
