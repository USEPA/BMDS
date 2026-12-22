import json

import numpy as np
import pytest

import pybmds
from pybmds.constants import BMDS_BLANK_VALUE, DistType, Models, PriorClass
from pybmds.exceptions import ConfigurationException
from pybmds.models import continuous
from pybmds.types.continuous import ContinuousModelSettings, ContinuousRiskType


@pytest.mark.parametrize(
    "model_class,increasing,rho_min,expected",
    [
        (continuous.Polynomial, False, None, (53.354, 93.708, 124.505, -40.65696)),
        (continuous.Power, False, None, (51.754, 90.798, 145.698, -40.92972)),
        (continuous.Polynomial, False, -18, (48.712, 90.570, 122.665, -39.74225)),
        (continuous.Power, False, -18, (46.604, 90.335, 145.433, -40.04420)),
        (continuous.Polynomial, True, -18, (27.446, 48.932, 82.546, -83.76182)),
        (continuous.Polynomial, False, 0, (53.354, 93.708, 124.505, -40.65696)),
        (continuous.Power, False, 0, (51.754, 90.798, 145.698, -40.92972)),
        (continuous.Polynomial, True, 0, (27.446, 48.932, 82.546, -83.76182)),
    ],
)
def test_dcp_profile(model_class, increasing, rho_min, expected):
    """Check 1,2-DCP fits against independent one-SD profiles with CV and both NCV rho ranges."""
    dataset = pybmds.ContinuousDataset(
        doses=[0, 15, 50, 150],
        ns=[18, 16, 17, 15],
        means=[3.2, 3.6, 3.8, 6.7] if increasing else [5.69, 5.4, 5.46, 4.54],
        stdevs=[0.6, 0.7, 0.9, 1.7] if increasing else [0.45, 0.39, 0.39, 0.57],
    )
    settings = dict(
        disttype=DistType.normal if rho_min is None else DistType.normal_ncv,
        is_increasing=increasing,
        priors=PriorClass.frequentist_restricted,
    )
    if model_class is continuous.Polynomial:
        settings["degree"] = 3
    model = model_class(dataset, settings)
    if rho_min is not None:
        model.settings.priors.get_prior("rho").min_value = rho_min
    result = model.execute()
    bmdl, bmd, bmdu, ll = expected
    assert result.fit.loglikelihood == pytest.approx(ll, abs=1e-3)
    assert result.bmd == pytest.approx(bmd, rel=0.005)
    assert result.bmdl == pytest.approx(bmdl, abs=0.02)
    assert result.bmdu == pytest.approx(bmdu, abs=0.02)


@pytest.mark.parametrize(
    "model_class",
    [
        continuous.Linear,
        continuous.Polynomial,
        continuous.Power,
        continuous.Hill,
        continuous.ExponentialM3,
        continuous.ExponentialM5,
    ],
)
def test_continuous_profile_confidence_level(cdataset3, model_class):
    """Exercise both profile crossings at 90% for every supported distribution."""
    distributions = [DistType.normal, DistType.normal_ncv]
    if model_class in (continuous.ExponentialM3, continuous.ExponentialM5):
        distributions.append(DistType.log_normal)
    for dist in distributions:
        settings = dict(disttype=dist, is_increasing=True, alpha=0.1)
        if model_class is continuous.Polynomial:
            settings["degree"] = 2
        result = model_class(cdataset3, settings).execute()
        assert result.has_completed
        assert 0 < result.bmdl < result.bmd < result.bmdu < np.inf, dist


class TestPriorOverrides:
    def test_poly(self, cdataset2, negative_cdataset):
        # fmt: off
        for settings, priors in [
            ({"disttype": DistType.normal, "is_increasing": True}, (0, 1e6)),
            ({"disttype": DistType.normal, "is_increasing": False}, (-1e6, 0)),
            ({"disttype": DistType.normal_ncv, "is_increasing": True}, (0, 18)),
            ({"disttype": DistType.normal_ncv, "is_increasing": False}, (-18, 0)),
            ({"disttype": DistType.normal, "priors": PriorClass.frequentist_unrestricted, "is_increasing": True}, (-1e6, 1e6)),
            ({"disttype": DistType.normal, "priors": PriorClass.frequentist_unrestricted, "is_increasing": False}, (-1e6, 1e6)),
            ({"disttype": DistType.normal_ncv, "priors": PriorClass.frequentist_unrestricted, "is_increasing": True}, (-18, 18)),
            ({"disttype": DistType.normal_ncv, "priors": PriorClass.frequentist_unrestricted, "is_increasing": False}, (-18, 18)),
        ]:  # fmt: on
            model = continuous.Polynomial(cdataset2, settings)
            b1 = model.settings.priors.get_prior("b1")
            assert b1.min_value == priors[0], settings
            assert b1.max_value == priors[1], settings

    def test_exp3(self, cdataset2):
        for settings, priors in [
            ({"priors": PriorClass.frequentist_restricted, "is_increasing": True}, (0, 20)),
            ({"priors": PriorClass.frequentist_restricted, "is_increasing": False}, (-20, 0)),
        ]:
            model = continuous.ExponentialM3(cdataset2, settings)
            c = model.settings.priors.get_prior("c")
            assert (c.min_value, c.max_value) == priors

    def test_exp5(self, cdataset2):
        for settings, priors in [
            ({"priors": PriorClass.frequentist_restricted, "is_increasing": True}, (0, 20)),
            ({"priors": PriorClass.frequentist_restricted, "is_increasing": False}, (-20, 0)),
        ]:
            model = continuous.ExponentialM5(cdataset2, settings)
            c = model.settings.priors.get_prior("c")
            assert (c.min_value, c.max_value) == priors

    def test_power(self, cdataset2):
        for settings, priors in [
            ({"disttype": DistType.normal}, [0.1, -100, 100]),
            ({"disttype": DistType.normal_ncv}, [1, -10000, 10000]),
        ]:
            model = continuous.Power(cdataset2, settings)
            v = model.settings.priors.get_prior("v")
            assert v.min_value == priors[1]
            assert v.max_value == priors[2]

    def test_bayes_only_models_reject_frequentist_priors(self, cdataset2):
        for Model in [
            continuous.MultiplicativeHill,
            continuous.InverseExponential,
            continuous.Lognormal,
            continuous.ContinuousGamma,
            continuous.LMS,
        ]:
            for prior_class in [
                PriorClass.frequentist_restricted,
                PriorClass.frequentist_unrestricted,
                PriorClass.bayesian,
            ]:
                with pytest.raises(ConfigurationException):
                    Model(cdataset2, {"priors": prior_class})


class TestBmdModelContinuous:
    def test_get_param_names(self, cdataset2):
        # test normal model case
        for m in [
            continuous.Power(dataset=cdataset2, settings=dict(disttype=DistType.normal)),
        ]:
            assert m.get_param_names() == ["g", "v", "n", "alpha"]
        m = continuous.Power(dataset=cdataset2, settings=dict(disttype=DistType.normal_ncv))
        assert m.get_param_names() == ["g", "v", "n", "rho", "alpha"]

        # test polynomial
        model = continuous.Linear(dataset=cdataset2, settings=dict(disttype=DistType.normal))
        assert model.get_param_names() == ["g", "b1", "alpha"]
        model = continuous.Polynomial(dataset=cdataset2, settings=dict(disttype=DistType.normal))
        assert model.get_param_names() == ["g", "b1", "b2", "alpha"]
        model = continuous.Polynomial(
            dataset=cdataset2, settings=dict(degree=3, disttype=DistType.normal)
        )
        assert model.get_param_names() == ["g", "b1", "b2", "b3", "alpha"]
        model = continuous.Polynomial(
            dataset=cdataset2, settings=dict(degree=3, disttype=DistType.normal_ncv)
        )
        assert model.get_param_names() == ["g", "b1", "b2", "b3", "rho", "alpha"]

        model = continuous.MultiplicativeHill(
            dataset=cdataset2,
            settings=dict(disttype=DistType.normal, priors=PriorClass.bayesian_loud),
        )
        assert model.get_param_names() == ["a", "b", "c", "d", "alpha"]

        model = continuous.MultiplicativeHill(
            dataset=cdataset2,
            settings=dict(disttype=DistType.normal_ncv, priors=PriorClass.bayesian_loud),
        )
        assert model.get_param_names() == ["a", "b", "c", "d", "rho", "alpha"]

        model = continuous.MultiplicativeHill(
            dataset=cdataset2,
            settings=dict(disttype=DistType.log_normal, priors=PriorClass.bayesian_loud),
        )
        assert model.get_param_names() == ["a", "b", "c", "d", "log-alpha"]

    def test_report(self, cdataset2):
        model = continuous.Hill(dataset=cdataset2)
        text = model.text()
        assert "Hill" in text
        assert "Model has not successfully executed; no results available." in text

        model.execute()
        text = model.text()
        assert "Hill" in text
        assert "Goodness of Fit:" in text
        assert "Likelihoods:" in text
        assert "Tests of Mean and Variance Fits:" in text

    def test_standalone_loud(self, cdataset2):
        model = continuous.Power(
            dataset=cdataset2,
            settings={
                "disttype": DistType.normal,
                "priors": PriorClass.bayesian_loud,
                "samples": 1000,
                "burnin": 100,
            },
        )

        result = model.execute()

        assert result is model.results
        assert model.has_results is True
        assert model.session is None
        assert result.bmd > 0
        assert "Model has not successfully executed" not in model.text()
        assert "Likelihoods:" not in model.text()
        assert "Tests of Mean and Variance Fits:" not in model.text()
        assert "Likelihoods:" not in result.text(model.dataset, model.settings)

    def test_default_prior_class(self, cdataset2):
        for Model, prior_class in [
            (continuous.ExponentialM3, PriorClass.frequentist_restricted),
            (continuous.ExponentialM5, PriorClass.frequentist_restricted),
            (continuous.Power, PriorClass.frequentist_restricted),
            (continuous.Hill, PriorClass.frequentist_restricted),
            (continuous.Linear, PriorClass.frequentist_unrestricted),
            (continuous.Polynomial, PriorClass.frequentist_restricted),
            (continuous.MultiplicativeHill, PriorClass.bayesian_loud),
            (continuous.InverseExponential, PriorClass.bayesian_loud),
            (continuous.Lognormal, PriorClass.bayesian_loud),
            (continuous.ContinuousGamma, PriorClass.bayesian_loud),
            (continuous.LMS, PriorClass.bayesian_loud),
        ]:
            assert Model(cdataset2).settings.priors.prior_class is prior_class

    @pytest.mark.mpl_image_compare
    def test_continuous_plot(self, cdataset2):
        model = continuous.Hill(dataset=cdataset2)
        model.execute()
        return model.plot()

    def test_automated_disttype_selection(self, cdataset, cidataset):
        # check that automated selection is correct for < 0.05
        model = continuous.Power(cdataset, settings=None)
        assert model.settings.disttype == DistType.normal_ncv
        assert model.dataset.anova().model_dump()["test2"]["TEST"] < 0.05

        # but we can override if we want
        model = continuous.Power(cdataset, settings=dict(disttype=DistType.normal))
        assert model.settings.disttype == DistType.normal

        # check that automated selection is correct for > 0.05
        model = continuous.Power(cidataset, settings=None)
        assert model.dataset.anova().model_dump()["test2"]["TEST"] > 0.05
        assert model.settings.disttype == DistType.normal

        # but we can override if we want
        model = continuous.Power(cdataset, settings=dict(disttype=DistType.normal_ncv))
        assert model.settings.disttype == DistType.normal_ncv

    def test_hybrid_model(self, cdataset):
        model = continuous.ExponentialM3(
            cdataset, settings=dict(bmr_type=pybmds.ContinuousRiskType.HybridExtra, bmr=0.1)
        )
        model.execute()
        assert model.results.bmd == pytest.approx(85.1, abs=0.1)

    def test_count_all_parameters_on_boundary(self):
        # linear dataset; the Polynomial parameter should be on boundary
        ds = pybmds.ContinuousDataset(
            doses=[0, 50, 100, 150],
            ns=[10, 10, 10, 10],
            means=[10, 15, 20, 25],
            stdevs=[2, 3, 4, 5],
        )
        penalized = continuous.Polynomial(ds, settings=dict(count_all_parameters_on_boundary=True))
        penalized.execute()
        unpenalized = continuous.Polynomial(
            ds, settings=dict(count_all_parameters_on_boundary=False)
        )
        unpenalized.execute()

        assert np.allclose(
            penalized.results.parameters.values,
            unpenalized.results.parameters.values,
        )
        assert np.isclose(
            penalized.results.fit.aic - 2,
            unpenalized.results.fit.aic,
        )


def test_fit_parameters(cdataset2):
    # check fit parameters for continuous modeling
    model = continuous.Power(cdataset2)
    res = model.execute()
    assert res.fit.loglikelihood == pytest.approx(res.deviance.loglikelihoods[3])


def test_increasing(cdataset2):
    """
    Basic tests to ensure AIC and BMD values are successfully created and stable for all model classes
    """
    # test increasing means dataset
    for Model, bmd_values, aic in [
        (continuous.ExponentialM3, [53, 50, 55], 3186),
        (continuous.ExponentialM5, [26, 23, 32], 3072),
        (continuous.Power, [26, 24, 30], 3070),
        (continuous.Hill, [28, 25, 32], 3072),
        (continuous.Linear, [26, 24, 28], 3068),
        (continuous.Polynomial, [26, 24, 29], 3070),
    ]:
        result = Model(cdataset2, settings=dict(disttype=DistType.normal)).execute()
        actual = [result.bmd, result.bmdl, result.bmdu]
        # for regenerating values
        # res = f"(continuous.{Model.__name__}, {np.round(actual, 0).astype(int).tolist()}, {round(result.fit.aic)}),"
        # print(res)
        assert pytest.approx(bmd_values, rel=0.05) == actual, Model.__name__
        assert pytest.approx(aic, rel=0.01) == result.fit.aic, Model.__name__


def test_decreasing(negative_cdataset):
    # test decreasing means dataset
    for Model, bmd_values, aic in [
        (continuous.ExponentialM3, [BMDS_BLANK_VALUE, BMDS_BLANK_VALUE, BMDS_BLANK_VALUE], 4298),
        (continuous.ExponentialM5, [BMDS_BLANK_VALUE, BMDS_BLANK_VALUE, BMDS_BLANK_VALUE], 4300),
        (continuous.Power, [56, 50, 64], 3080),
        (continuous.Hill, [63, 56, 70], 3086),
        (continuous.Linear, [35, 33, 38], 3117),
        (continuous.Polynomial, [52, 47, 60], 3077),
    ]:
        model = Model(negative_cdataset, settings=dict(disttype=DistType.normal))
        result = model.execute()
        actual = [result.bmd, result.bmdl, result.bmdu]
        # for regenerating values
        # res = f"(continuous.{Model.__name__}, {np.round(actual, 0).astype(int).tolist()}, {round(result.fit.aic)}),"
        # print(res)
        assert pytest.approx(bmd_values, rel=0.1) == actual, Model.__name__
        assert pytest.approx(aic, rel=0.1) == result.fit.aic, Model.__name__


def test_continuous_float_counts(cdataset2):
    # ensure float based data works
    cdataset2.ns = [n + 0.1 for n in cdataset2.ns]
    for Model, bmd_values, aic in [
        (continuous.Power, [25.9, 24.3, 29.8], 3067),
    ]:
        model = Model(cdataset2, settings=dict(disttype=DistType.normal))
        result = model.execute()
        actual = [result.bmd, result.bmdl, result.bmdu]
        assert pytest.approx(bmd_values, rel=0.05) == actual
        assert pytest.approx(aic, rel=0.01) == result.fit.aic


@pytest.mark.parametrize("disttype", [DistType.normal, DistType.normal_ncv])
def test_power_covariance_dose_units(disttype):
    def fit(max_dose):
        dataset = pybmds.ContinuousDataset(
            doses=np.linspace(0, max_dose, 5).tolist(),
            ns=[100] * 5,
            means=[10, 12, 19, 31, 50],
            stdevs=[3] * 5,
        )
        result = continuous.Power(dataset, dict(disttype=disttype)).execute()
        assert result.has_completed
        return result.parameters

    reference = fit(1)
    max_dose = 200
    scaled = fit(max_dose)
    # Express v as the response increment v * dose**n at the highest dose.
    # Its variance and cross-covariances must be independent of the dose units.
    v, n = scaled.values[1:3]
    increment = v * max_dose**n
    assert increment == pytest.approx(reference.values[1])
    jacobian = np.eye(len(scaled.values))
    jacobian[1, 1] = max_dose**n
    jacobian[1, 2] = increment * np.log(max_dose)
    np.testing.assert_allclose(
        jacobian @ scaled.cov @ jacobian.T, reference.cov, rtol=1e-6, atol=1e-10
    )


def test_variance(cdataset2):
    model = continuous.Power(cdataset2, dict(disttype=DistType.normal))
    result = model.execute()
    actual = [result.bmd, result.bmdl, result.bmdu]
    # print(f"{actual[0]:.1f}, {actual[1]:.1f}, {actual[2]:.1f}")
    assert model.settings.disttype is DistType.normal
    assert pytest.approx(actual, rel=0.05) == [25.9, 24.4, 29.8]
    assert result.parameters.names == ["g", "v", "n", "alpha"]

    model = continuous.Power(cdataset2, dict(disttype=DistType.normal_ncv))
    result = model.execute()
    actual = [result.bmd, result.bmdl, result.bmdu]
    # print(f"{actual[0]:.1f}, {actual[1]:.1f}, {actual[2]:.1f}")
    assert model.settings.disttype is DistType.normal_ncv
    assert result.parameters.names == ["g", "v", "n", "rho", "alpha"]
    assert pytest.approx(actual, rel=0.05) == [14.6, 13.1, 17.3]

    # only Exp can be used
    model = continuous.ExponentialM5(cdataset2, dict(disttype=DistType.log_normal))
    result = model.execute()
    actual = [result.bmd, result.bmdl, result.bmdu]
    # print(f"{actual[0]:.1f}, {actual[1]:.1f}, {actual[2]:.1f}")
    assert model.settings.disttype is DistType.log_normal
    assert pytest.approx(actual, rel=0.05) == [10.3, 9.33, 13.9]
    assert result.parameters.names == ["a", "b", "c", "d", "log-alpha"]


@pytest.mark.parametrize("increasing", [True, False])
@pytest.mark.parametrize(
    "changes, bmr, expected",
    [
        # x² - 3x initially moves in the opposite direction.
        ([0, -2, -2, 0, 4], 1, (3 + np.sqrt(13)) / 2),
        # 4x - x² reaches the target at both 1 and 3, then returns to control.
        ([0, 3, 4, 3, 0], 3, 1),
    ],
)
def test_polynomial_first_adverse_crossing(increasing, changes, bmr, expected):
    dataset = pybmds.ContinuousDataset(
        doses=[0, 1, 2, 3, 4],
        ns=[20] * 5,
        means=[10 + (change if increasing else -change) for change in changes],
        stdevs=[0.5] * 5,
    )
    settings = dict(
        degree=2,
        disttype=DistType.normal,
        priors=PriorClass.frequentist_unrestricted,
        is_increasing=increasing,
        bmr_type=ContinuousRiskType.AbsoluteDeviation,
        bmr=bmr,
    )
    result = continuous.Polynomial(dataset, settings).execute()
    assert result.bmd == pytest.approx(expected, abs=0.001)


def test_continuous_polynomial(cdataset2):
    # compare bmd, bmdl, bmdu, aic values
    for degree, bmd_values, aic in [
        (1, [25.84, 24.358, 27.529], 3067.8),
        (2, [25.984, 24.328, 28.642], 3069.8),
        (3, [26.803, 24.259, 28.908], 3070.3),
        (4, [26.137, 24.336, 28.713], 3069.9),
    ]:
        settings = ContinuousModelSettings(degree=degree)
        result = continuous.Polynomial(cdataset2, settings).execute()
        actual = [result.bmd, result.bmdl, result.bmdu]
        # for regenerating values
        # res = f"({degree}, {np.round(actual, 3).tolist()}, {round(result.fit.aic, 1)}),"
        # print(res)
        assert pytest.approx(actual, rel=0.05) == bmd_values, degree
        assert pytest.approx(aic, rel=0.01) == result.fit.aic, degree


def test_continuous_session(cdataset2):
    session = pybmds.Session(dataset=cdataset2)
    session.add_default_models()
    session.execute()
    for model in session.models:
        model.results = model.execute()
    d = session.to_dict()
    # ensure json-serializable
    json.dumps(d)


def test_increasing_lognormal(cdataset2):
    session = pybmds.Session(dataset=cdataset2)
    settings = dict(disttype=DistType.log_normal)
    for model in (Models.ExponentialM3, Models.ExponentialM5):
        session.add_model(model, settings)
    session.execute()
    for model in session.models:
        assert model.results.has_completed is True
        assert model.results.bmd != BMDS_BLANK_VALUE

    session = pybmds.Session(dataset=cdataset2)
    settings = dict(disttype=DistType.log_normal)
    for model in (Models.Hill, Models.Power, Models.Polynomial):
        with pytest.raises(ConfigurationException):
            session.add_model(model, settings)


@pytest.mark.parametrize(
    "model_class,disttype",
    [
        (continuous.Power, DistType.normal),
        (continuous.Polynomial, DistType.normal),
        (continuous.ExponentialM3, DistType.normal),
        (continuous.ExponentialM5, DistType.normal),
        (continuous.ExponentialM3, DistType.log_normal),
        (continuous.ExponentialM5, DistType.log_normal),
    ],
)
@pytest.mark.parametrize("increasing,target", [(True, 14.0), (False, 1.5)])
def test_point_estimate(cdataset, cdataset3, model_class, disttype, increasing, target):
    model = model_class(
        cdataset3 if increasing else cdataset,
        dict(disttype=disttype, bmr_type=ContinuousRiskType.PointEstimate, bmr=target),
    )
    result = model.execute()
    assert result.has_completed
    assert 0 < result.bmdl < result.bmd < result.bmdu < np.inf
    response = model.dr_curve(np.array([result.bmd]), result.parameters.values)
    assert response[0] == pytest.approx(target, rel=1e-5)


@pytest.mark.parametrize(
    "model_class,restricted",
    [
        (continuous.ExponentialM3, True),
        (continuous.ExponentialM5, True),
        (continuous.Hill, True),
        (continuous.Polynomial, True),
        (continuous.Power, True),
        (continuous.Linear, False),
        (continuous.Hill, False),
        (continuous.Polynomial, False),
        (continuous.Power, False),
    ],
)
def test_unreachable_point_estimate(model_class, restricted):
    dataset = pybmds.ContinuousDataset(
        doses=[0, 50, 100, 200, 400],
        ns=[20] * 5,
        means=[5.26, 5.76, 6.13, 8.24, 9.23],
        stdevs=[2.23, 1.47, 2.47, 2.24, 1.56],
    )
    settings = dict(
        bmr_type=ContinuousRiskType.PointEstimate,
        bmr=1.0,
        is_increasing=True,
        priors=PriorClass.frequentist_restricted
        if restricted
        else PriorClass.frequentist_unrestricted,
    )
    if model_class is continuous.Polynomial:
        settings["degree"] = 2
    model = model_class(dataset, settings)
    result = model.execute()

    assert not result.has_completed
    assert model.structs.result.bmd == BMDS_BLANK_VALUE
    assert result.bmdl == result.bmd == result.bmdu == BMDS_BLANK_VALUE
    assert result.fit.bmd_dist.size == 0
    assert np.isfinite(result.fit.aic) and result.fit.aic != BMDS_BLANK_VALUE


def test_lognormal_gof_uses_log_variance():
    doses = np.array([0.0, 0.07, 0.15, 0.25, 0.38, 0.54, 0.72, 0.85, 1.0])
    means = 9.19 * (3 - 2 * np.exp(-((2.4 * doses) ** 1.4)))
    dataset = pybmds.ContinuousDataset(
        doses=doses, ns=[400] * len(doses), means=means, stdevs=means * np.sqrt(np.expm1(3.87))
    )
    disttype = DistType.log_normal
    model = continuous.ExponentialM5(
        dataset, dict(disttype=disttype, bmr_type=ContinuousRiskType.RelativeDeviation, bmr=0.1)
    )
    result = model.execute()
    assert result.has_completed
    gof = result.gof
    log_variance = np.exp(result.parameters.values[-1])
    assert log_variance == pytest.approx(3.87, rel=0.01)

    median = model.dr_curve(doses, result.parameters.values)
    fitted_mean = median * np.exp(log_variance / 2)
    fitted_sd = fitted_mean * np.sqrt(np.expm1(log_variance))
    assert gof.est_mean == pytest.approx(fitted_mean)
    assert gof.est_mean[0] == pytest.approx(9.19, rel=0.01)
    assert gof.est_sd == pytest.approx(fitted_sd)
    observed_log_mean = np.log(means) - np.log1p((np.asarray(dataset.stdevs) / means) ** 2) / 2
    expected_residual = (observed_log_mean - np.log(median)) / np.sqrt(log_variance / gof.size)
    assert gof.residual == pytest.approx(expected_residual)

    mean_headers, mean_rows = gof.get_tbl_data_means(disttype)
    sd_headers, sd_rows = gof.get_tbl_data_sds(disttype)
    assert mean_headers == (
        "Dose|N|Sample Mean|Approximate Sample Median|Model Fitted Median|Scaled Residual"
    )
    assert sd_headers == "Dose|N|Sample SD|Approximate Sample GSD|Model Fitted GSD|Scaled Residual"
    mean_columns = dict(zip(mean_headers.split("|"), np.asarray(mean_rows).T, strict=True))
    sd_columns = dict(zip(sd_headers.split("|"), np.asarray(sd_rows).T, strict=True))
    assert mean_columns["Sample Mean"] == pytest.approx(gof.obs_mean)
    assert sd_columns["Sample SD"] == pytest.approx(gof.obs_sd)
    assert mean_columns["Model Fitted Median"] == pytest.approx(median)
    assert mean_columns["Scaled Residual"] == pytest.approx(expected_residual)
    assert sd_columns["Model Fitted GSD"] == pytest.approx(
        np.full(len(doses), np.exp(np.sqrt(log_variance)))
    )


@pytest.fixture
def expm5_dataset():
    doses = np.array([0.0, 0.07, 0.15, 0.25, 0.38, 0.54, 0.72, 0.85, 1.0])
    means = 2 * (3 - 2 * np.exp(-((2.4 * doses) ** 1.4)))
    return pybmds.ContinuousDataset(
        doses=doses, ns=[400] * len(doses), means=means, stdevs=[0.16] * len(doses)
    )


@pytest.mark.parametrize(
    "model_class, parameter",
    [(continuous.Hill, "alpha"), (continuous.ExponentialM5, "c")],
)
@pytest.mark.parametrize("priors", [PriorClass.frequentist_restricted, PriorClass.bayesian])
def test_exponentiated_parameter_intervals(expm5_dataset, model_class, parameter, priors):
    model = model_class(expm5_dataset, dict(disttype=DistType.normal, priors=priors))
    params = model.execute().parameters
    i = params.names.index(parameter)
    assert not params.bounded[i]
    estimate = params.values[i]
    # The covariance is on the log scale, while the estimate is already exponentiated.
    expected_se = estimate * np.sqrt(params.cov[i, i])
    assert params.se[i] == pytest.approx(expected_se)
    assert params.lower_ci[i] == pytest.approx(estimate - 1.959964 * expected_se)
    assert params.upper_ci[i] == pytest.approx(estimate + 1.959964 * expected_se)


@pytest.mark.parametrize("disttype", [DistType.normal, DistType.log_normal])
def test_exp3_objective_excludes_unused_c_prior(expm5_dataset, disttype):
    def fit(stdev):
        model = continuous.ExponentialM3(
            expm5_dataset, dict(disttype=disttype, priors=PriorClass.bayesian)
        )
        model.settings.priors = model.settings.priors.model_copy(deep=True)
        model.settings.priors.update("c", stdev=stdev)
        result = model.execute()
        assert result.has_completed
        return model.structs.result.max

    # Doubling the unused prior's SD would add log(2) to the uncorrected objective.
    assert fit(2.0) == pytest.approx(fit(1.0), abs=1e-5)


def test_bayesian_expm5_marginal_likelihood_is_dose_scale_invariant(expm5_dataset):
    settings = dict(disttype=DistType.normal, priors=PriorClass.bayesian)
    model = continuous.ExponentialM5(expm5_dataset, settings)
    result = model.execute()
    # The fixture's maximum dose is one, so the reported covariance is on the fit scale.
    cov = result.parameters.cov
    expected = model.structs.result.max - np.linalg.slogdet(2 * np.pi * cov)[1] / 2
    assert result.fit.bic_equiv == pytest.approx(expected, abs=1e-6)

    scaled = pybmds.ContinuousDataset(
        doses=np.asarray(expm5_dataset.doses) * 200,
        ns=expm5_dataset.ns,
        means=expm5_dataset.means,
        stdevs=expm5_dataset.stdevs,
    )
    scaled_result = continuous.ExponentialM5(scaled, settings).execute()
    assert scaled_result.fit.bic_equiv == pytest.approx(expected, abs=1e-5)


def test_bayesian_normal_expm5_gof_degrees_of_freedom(expm5_dataset):
    model = continuous.ExponentialM5(
        expm5_dataset, dict(disttype=DistType.normal, priors=PriorClass.bayesian)
    )
    result = model.execute()
    assert result.has_completed
    assert model.structs.result.model_df == pytest.approx(5.0, abs=0.01)
    assert model.structs.result.total_df == pytest.approx(len(expm5_dataset.doses) - 5.0, abs=0.01)


@pytest.mark.parametrize(
    "model_class, expected",
    [
        (continuous.ExponentialM3, (82.74, 89.15, 96.60)),
        (continuous.ExponentialM5, (58.48, 70.20, 82.75)),
    ],
)
def test_decreasing_lognormal_stddev_profile(cdataset, model_class, expected):
    settings = dict(
        disttype=DistType.log_normal,
        bmr_type=ContinuousRiskType.StandardDeviation,
        bmr=1.0,
        is_increasing=False,
    )
    result = model_class(cdataset, settings).execute()
    assert result.bmdl == pytest.approx(expected[0], rel=0.002)
    assert result.bmd == pytest.approx(expected[1], abs=0.005)
    assert result.bmdu == pytest.approx(expected[2], rel=0.002)


def test_decreasing_lognormal():
    ds = pybmds.ContinuousDataset(
        doses=[0, 10, 50, 100, 250],
        ns=[30, 30, 30, 30, 30],
        means=[0.116, 0.113, 0.108, 0.108, 0.106],
        stdevs=[0.006, 0.006, 0.004, 0.009, 0.008],
    )

    session = pybmds.Session(dataset=ds)
    settings = dict(disttype=DistType.log_normal)
    for model in (Models.ExponentialM3, Models.ExponentialM5):
        session.add_model(model, settings)
    session.execute()
    for model, bmd in zip(session.models, [213, 41], strict=True):
        assert model.results.has_completed is True
        assert model.results.bmd == pytest.approx(bmd, rel=0.05)

    session = pybmds.Session(dataset=ds)
    settings = dict(disttype=DistType.log_normal)
    for model in (Models.Hill, Models.Power, Models.Polynomial):
        with pytest.raises(ConfigurationException):
            session.add_model(model, settings)


def test_decreasing_lognormal_profile_bounds():
    """Verify ExpM3 and ExpM5 profile bounds match independent likelihood profiling."""
    ds = pybmds.ContinuousDataset(
        doses=[0, 10, 50, 100, 250],
        ns=[30, 30, 30, 30, 30],
        means=[0.116, 0.113, 0.108, 0.108, 0.106],
        stdevs=[0.006, 0.006, 0.004, 0.009, 0.008],
    )
    settings = dict(disttype=DistType.log_normal)

    # Exponential M3: regression guard
    res_m3 = continuous.ExponentialM3(ds, settings=settings).execute()
    assert res_m3.bmdl == pytest.approx(160.20, rel=1e-2)
    assert res_m3.bmd == pytest.approx(212.72, rel=1e-2)
    assert res_m3.bmdu == pytest.approx(316.36, rel=1e-2)

    # Exponential M5: BMDL ~ 10.25, BMD ~ 40.75, BMDU unbounded (BMDS_BLANK_VALUE)
    res_m5 = continuous.ExponentialM5(ds, settings=settings).execute()
    assert res_m5.bmd == pytest.approx(40.75, rel=1e-2)
    assert res_m5.bmdl == pytest.approx(10.25, rel=2e-2)
    assert res_m5.bmdu == BMDS_BLANK_VALUE


@pytest.mark.parametrize(
    "multiplier",
    [
        0.1,
        1.0,
        10.0,
        100.0,
        1000.0,
    ],
)
def test_decreasing_lognormal_expm5_response_scaling(multiplier):
    """Scaling all means and SDs by a positive constant must leave BMDL, BMD, and BMDU invariant."""
    means = [0.116, 0.113, 0.108, 0.108, 0.106]
    stdevs = [0.006, 0.006, 0.004, 0.009, 0.008]

    ds = pybmds.ContinuousDataset(
        doses=[0, 10, 50, 100, 250],
        ns=[30, 30, 30, 30, 30],
        means=[m * multiplier for m in means],
        stdevs=[s * multiplier for s in stdevs],
    )
    res = continuous.ExponentialM5(ds, settings=dict(disttype=DistType.log_normal)).execute()

    assert res.bmd == pytest.approx(40.75, rel=1e-2)
    assert res.bmdl == pytest.approx(10.25, rel=2e-2)
    assert res.bmdu == BMDS_BLANK_VALUE
