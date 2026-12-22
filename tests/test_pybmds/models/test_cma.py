import json
from types import SimpleNamespace

import numpy as np
import pytest

import pybmds
from pybmds.constants import BMDS_BLANK_VALUE, DistType, PriorClass
from pybmds.models import continuous
from pybmds.models.cma import BmdModelAveragingContinuous
from pybmds.types.cma import ContinuousModelAverage, ContinuousModelAverageResult
from pybmds.types.continuous import ContinuousModelSettings


class TestContinuousMa:
    @pytest.fixture
    def bridge_session(self):
        dataset = pybmds.ContinuousDataset(
            doses=[0, 50, 100, 200, 400],
            ns=[200] * 5,
            means=[5.26, 5.56, 6.13, 8.24, 11.23],
            stdevs=[2.23, 2.37, 2.45, 2.64, 2.99],
        )
        return pybmds.Session(dataset=dataset)

    @pytest.mark.parametrize(
        ("models", "bmr", "expect_weights"),
        [
            ([pybmds.Models.Power, pybmds.Models.ExponentialM3], 1, True),
            ([pybmds.Models.Hill, pybmds.Models.ExponentialM5], 1000, False),
        ],
        ids=["large-groups", "no-usable-models"],
    )
    def test_bridge_weights_required_for_mixture(self, bridge_session, models, bmr, expect_weights):
        for model in models:
            bridge_session.add_model(
                model,
                {
                    "disttype": DistType.normal,
                    "priors": PriorClass.bayesian_loud,
                    "n_chains": 1,
                    "samples": 1000,
                    "burnin": 100,
                    "seed": 421,
                    "bmr": bmr,
                },
            )
        bridge_session.add_model_averaging(weight_option="bridge")
        average = bridge_session.model_average

        if expect_weights:
            bridge_session.execute()
            native = average.structs.result
            assert all(model.bmdsRes.validResult for model in native.models)
            factors = np.array([model.combinedLoudRes.int_factor for model in native.models])
            assert np.isfinite(factors).all()
            assert (factors != BMDS_BLANK_VALUE).all()
            weights = average.results.posteriors
            assert np.isfinite(weights).all()
            assert (weights > 0).all()
            assert weights.sum() == pytest.approx(1.0)
            expected = np.exp(factors - factors.max())
            np.testing.assert_allclose(weights, expected / expected.sum())
            assert np.isfinite(average.results.bmd) and average.results.bmd > 0
        else:
            with pytest.raises(
                RuntimeError, match="could not compute valid normalized Bridge weights"
            ):
                bridge_session.execute()
            native = average.structs.result
            assert all(not model.bmdsRes.validResult for model in native.models)
            assert native.bmdsRes.BMD_MA == BMDS_BLANK_VALUE
            assert native.bmd_dist == []
            assert average.results is None

    def test_bridge_accepts_negative_log_means(self):
        dataset = pybmds.ContinuousDataset(
            doses=[0, 25, 50, 75, 100],
            ns=[20] * 5,
            means=[0.06, 0.08, 0.13, 0.25, 0.30],
            stdevs=[0.04, 0.043, 0.038, 0.044, 0.037],
        )
        session = pybmds.Session(dataset=dataset)
        for model in (pybmds.Models.ExponentialM3, pybmds.Models.ExponentialM5):
            session.add_model(
                model,
                dict(
                    priors=PriorClass.bayesian_loud,
                    disttype=DistType.log_normal,
                    bmr_type=pybmds.ContinuousRiskType.RelativeDeviation,
                    bmr=0.1,
                    n_chains=2,
                    samples=1000,
                    burnin=100,
                    seed=123,
                ),
            )
        session.add_model_averaging(weight_option="bridge")
        session.execute()

        average = session.model_average
        factors = np.array([m.combinedLoudRes.int_factor for m in average.structs.result.models])
        assert np.isfinite(factors).all()
        assert (factors != BMDS_BLANK_VALUE).all()
        weights = average.results.posteriors
        assert (weights > 0).all()
        expected = np.exp(factors - factors.max())
        np.testing.assert_allclose(weights, expected / expected.sum())

    def test_model_settings_accept_defaults_instances_and_dicts(self):
        defaults = BmdModelAveragingContinuous.get_model_settings(None, None)
        assert isinstance(defaults, ContinuousModelSettings)
        assert BmdModelAveragingContinuous.get_model_settings(None, defaults) is defaults
        assert BmdModelAveragingContinuous.get_model_settings(None, {"alpha": 0.1}).alpha == 0.1

    def test_loud_model_average_rejects_unsupported_bmr_on_any_model(self, cdataset3):
        session = pybmds.Session(dataset=cdataset3)
        settings = {"priors": PriorClass.bayesian_loud, "disttype": DistType.normal}
        session.add_model(pybmds.Models.Power, settings)
        session.add_model(pybmds.Models.Hill, settings)
        session.add_model_averaging()

        session.model_average.models[1].settings.bmr_type = pybmds.ContinuousRiskType.HybridExtra

        with pytest.raises(ValueError, match="Standard Deviation or Relative Deviation"):
            session.execute()

    def test_mixed_distribution_waic_is_model_order_invariant(self):
        dataset = pybmds.ContinuousDataset(
            doses=[0, 50, 100, 200, 400],
            ns=[20, 20, 20, 20, 20],
            means=[5.26, 5.56, 6.13, 8.24, 11.23],
            stdevs=[2.23, 2.37, 2.45, 2.64, 2.99],
        )
        power = (pybmds.Models.Power, DistType.normal)
        exp3_lognormal = (pybmds.Models.ExponentialM3, DistType.log_normal)

        def execute(order):
            session = pybmds.Session(dataset=dataset)
            for model, disttype in order:
                session.add_model(
                    model,
                    {
                        "disttype": disttype,
                        "priors": PriorClass.bayesian_loud,
                        "n_chains": 1,
                        "samples": 1000,
                        "burnin": 100,
                        "seed": 421,
                    },
                )
            session.add_model_averaging()
            session.execute()
            return {
                (model.bmd_model_class.id, model.settings.disttype): {
                    "waic": waic,
                    "residuals": np.asarray(model.results.gof.residual, dtype=float),
                }
                for model, waic in zip(
                    session.model_average.models,
                    session.model_average.results.model_waics,
                    strict=True,
                )
            }

        forward = execute([power, exp3_lognormal])
        reverse = execute([exp3_lognormal, power])

        assert forward.keys() == reverse.keys()
        for key in forward:
            assert forward[key]["waic"] == pytest.approx(reverse[key]["waic"])
            np.testing.assert_allclose(
                forward[key]["residuals"], reverse[key]["residuals"], rtol=0, atol=0
            )

    def test_continuous_individual_loud_ma_uses_individual_data(self, cidataset):
        session = pybmds.Session(dataset=cidataset)
        session.add_model(pybmds.Models.Power, {"priors": PriorClass.bayesian_loud})
        session.models[0].settings.samples = 1000
        session.models[0].settings.burnin = 100
        session.models[0].prepare_for_loud_model_average()
        session.add_model_averaging()

        structs = ContinuousModelAverage(
            session.dataset,
            session.model_average.models,
            session.ma_weights,
            session.weight_option,
        )

        assert structs.analysis.n == len(cidataset.individual_doses)
        assert structs.analysis.doses == cidataset.individual_doses
        assert structs.analysis.Y == cidataset.responses
        assert structs.analysis.sd == []
        assert structs.analysis.n_group == []

    def test_continuous_individual_loud_power_is_independent_of_row_order(self):
        doses = np.repeat([0, 5, 10, 20], 5)
        responses = np.repeat([10, 12, 16, 27], 5) + np.tile([-0.8, -0.4, 0.1, 0.3, 0.9], 4)
        grouped = np.arange(20)
        interleaved = grouped.reshape(4, 5).T.ravel()
        shuffled = np.random.default_rng(92).permutation(20)
        estimates = []
        for order in (grouped, interleaved, shuffled):
            dataset = pybmds.ContinuousIndividualDataset(
                doses=doses[order].tolist(), responses=responses[order].tolist()
            )
            model = continuous.Power(
                dataset,
                {
                    "priors": PriorClass.bayesian_loud,
                    "disttype": DistType.normal,
                    "n_chains": 1,
                    "samples": 1000,
                    "burnin": 100,
                    "seed": 421,
                },
            )
            result = model.execute()
            assert np.isfinite(result.bmd) and result.bmd > 0
            estimates.append(result.bmd)

        # With a fixed seed, allow 0.005 relative and absolute numerical error in the BMD.
        np.testing.assert_allclose(estimates[1:], estimates[0], rtol=0.005, atol=0.005)

    def test_continuous_individual_loud_rejects_nonfinite_initial_posterior(self, cidataset):
        model = continuous.Power(
            cidataset,
            {
                "priors": PriorClass.bayesian_loud,
                "disttype": DistType.normal,
                "n_chains": 1,
                "samples": 1000,
                "burnin": 100,
                "seed": 421,
            },
        )
        model.settings.priors.update("m0", scale=0)

        with pytest.raises(
            RuntimeError, match="Non-finite posterior in initial LOUD slice sampler"
        ):
            model.execute()

    def test_loud_mcmc_settings_are_staged_for_continuous_ma(self, cdataset3):
        session = pybmds.Session(dataset=cdataset3)
        session.add_model(
            pybmds.Models.Power,
            {
                "disttype": DistType.normal,
                "priors": PriorClass.bayesian_loud,
                "n_chains": 4,
                "samples": 25_000,
                "seed": 123,
            },
        )
        session.models[0].prepare_for_loud_model_average()
        session.add_model_averaging()

        structs = ContinuousModelAverage(
            session.dataset,
            session.model_average.models,
            session.ma_weights,
            session.weight_option,
        )

        assert structs.n_chains == 4
        assert structs.seed == 123
        assert structs.average.seed == 123
        assert structs.analysis.samples == 25_000
        assert structs.analysis.chains == 4

    def test_continuous_ma_session(self, cdataset3):
        # check execution and it can be json serialized
        session = pybmds.Session(dataset=cdataset3)
        session.add_default_bayesian_models()
        session.execute()
        d = session.to_dict()
        assert isinstance(json.dumps(d), str)

        # check bmd values exist and are valid
        res = session.model_average.results
        assert np.allclose([0.036, 0.079, 0.22], [res.bmdl, res.bmd, res.bmdu], atol=5)

    def test_decreasing_relative_deviation_loud_uses_requested_bmr(self):
        dataset = pybmds.ContinuousDataset(
            doses=[0, 25, 50, 100],
            ns=[27, 27, 28, 28],
            means=[15, 8, 7, 2],
            stdevs=[5, 6, 4, 3],
        )
        settings = {
            "bmr_type": pybmds.ContinuousRiskType.RelativeDeviation,
            "bmr": 0.1,
            "priors": PriorClass.bayesian_loud,
            "samples": 1000,
            "burnin": 100,
            "seed": 123,
        }

        session = pybmds.Session(dataset=dataset)
        for model, disttype in [
            (pybmds.Models.Power, DistType.normal),
            (pybmds.Models.Power, DistType.normal_ncv),
            (pybmds.Models.Hill, DistType.normal),
            (pybmds.Models.Hill, DistType.normal_ncv),
            (pybmds.Models.ExponentialM3, DistType.normal),
            (pybmds.Models.ExponentialM3, DistType.normal_ncv),
            (pybmds.Models.ExponentialM3, DistType.log_normal),
        ]:
            session.add_model(model, {**settings, "disttype": disttype})
        session.add_model_averaging()
        session.execute()

        bmd_by_model = {model.name(): model.results.bmd for model in session.model_average.models}

        assert bmd_by_model == pytest.approx(
            {
                "Power (CV)": 6.910009,
                "Power (NCV)": 4.388510,
                "Hill (CV)": 35.358009,
                "Hill (NCV)": 6.618328,
                "Exponential 3 (CV)": 5.462038,
                "Exponential 3 (NCV)": 7.449924,
                "Exponential 3 (Lognormal)": 5.962154,
            },
            abs=0.005,
        )

        # Each Exp3 draw must reach the requested decrease on its own curve.
        average = session.model_average
        for i, model in enumerate(average.models):
            if isinstance(model, continuous.ExponentialM3):
                doses = average.results.model_bmd_dist[i]
                parms = average.results.model_parm_dist[i]
                ratio = np.exp(-((parms[..., 1] * doses) ** parms[..., 2]))
                np.testing.assert_allclose(ratio, 1 - settings["bmr"], atol=1e-6)

    def test_decreasing_lognormal_standard_deviation_uses_decreasing_side_delta(self):
        dataset = pybmds.ContinuousDataset(
            doses=[0, 25, 50, 100],
            ns=[27, 27, 28, 28],
            means=[15, 8, 7, 2],
            stdevs=[5, 6, 4, 3],
        )
        model = continuous.ExponentialM3(
            dataset,
            {
                "bmr_type": pybmds.ContinuousRiskType.StandardDeviation,
                "bmr": 2.0,
                "disttype": DistType.log_normal,
                "priors": PriorClass.bayesian_loud,
                "samples": 1000,
                "burnin": 100,
                "seed": 123,
            },
        )

        result = model.execute()

        # Median of the per-draw solutions to (b * BMD)^d = 2 * sigma_log.
        assert result.bmd == pytest.approx(81.227815, abs=0.005)

    def test_prior_weights(self, cdataset3):
        # default; equal weights
        session = pybmds.Session(dataset=cdataset3)
        session.add_model(
            pybmds.Models.Power, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model(
            pybmds.Models.Hill, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model_averaging()
        assert np.allclose(session.ma_weights, [0.5, 0.5])
        session.execute()
        priors_by_model = {
            model.name(): prior
            for model, prior in zip(
                session.model_average.models, session.model_average.results.priors, strict=True
            )
        }
        posteriors_by_model = {
            model.name(): posterior
            for model, posterior in zip(
                session.model_average.models,
                session.model_average.results.posteriors,
                strict=True,
            )
        }
        assert np.allclose(list(priors_by_model.values()), [0.5, 0.5])
        assert posteriors_by_model["Power (CV)"] == pytest.approx(0.0043, abs=0.05)
        assert posteriors_by_model["Hill (CV)"] == pytest.approx(0.9957, abs=0.05)

        # custom; propagate through results
        session = pybmds.Session(dataset=cdataset3)
        session.add_model(
            pybmds.Models.Power, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model(
            pybmds.Models.Hill, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model_averaging(weights=[0.9, 0.1])
        assert np.allclose(session.ma_weights, [0.9, 0.1])
        session.execute()
        priors_by_model = {
            model.name(): prior
            for model, prior in zip(
                session.model_average.models, session.model_average.results.priors, strict=True
            )
        }
        assert priors_by_model == pytest.approx({"Power (CV)": 0.9, "Hill (CV)": 0.1})
        results = session.model_average.results
        scores = np.asarray(results.model_waics)
        expected = np.exp(scores - scores.max()) * results.priors
        np.testing.assert_allclose(results.posteriors, expected / expected.sum())

    def test_loud_ma_preserves_nonfinite_parameter_draw_rows(self):
        analysis = SimpleNamespace(
            result=SimpleNamespace(
                bmd_dist=np.array([0.1, np.inf, 0.3]),
                post_probs=np.array([1.0]),
                bmdsRes=SimpleNamespace(BMDL_MA=0.1, BMD_MA=0.2, BMDU_MA=0.3),
                models=[
                    SimpleNamespace(
                        loudRes=SimpleNamespace(
                            ll=-97.74373,
                            BMD=np.array([0.1, np.inf, 0.3]),
                            parms=np.array(
                                [
                                    [1.0, 2.0],
                                    [np.nan, 3.0],
                                    [4.0, np.inf],
                                ]
                            ),
                            pval=0.5,
                        )
                    )
                ],
            ),
            average=SimpleNamespace(modelPriors=np.array([1.0])),
        )
        model_results = [
            SimpleNamespace(
                plotting=SimpleNamespace(
                    dr_x=np.array([0.0, 1.0]),
                    dr_y=np.array([10.0, 9.0]),
                )
            )
        ]

        result = ContinuousModelAverageResult.from_cpp(analysis, model_results)

        assert result.model_parm_dist[0].shape == (3, 2)
        assert np.isnan(result.model_parm_dist[0][1, 0])
        assert np.isnan(result.model_parm_dist[0][1, 1])
        assert np.isnan(result.model_parm_dist[0][2, 0])
        assert np.isnan(result.model_parm_dist[0][2, 1])
        assert np.isinf(result.bmd_dist[1])
        assert np.isnan(result.model_bmd_dist[0][1])
        assert np.isnan(result.model_bmd_dist[0][2])

        payload = result.model_dump()
        assert payload["bmd_dist"] == [0.1, None, 0.3]
        assert payload["model_bmd_dist"] == [[0.1, None, None]]
        assert payload["model_parm_dist"] == [[[1.0, 2.0], [None, None], [None, None]]]
        assert isinstance(json.dumps(payload, allow_nan=False), str)

        rehydrated = ContinuousModelAverageResult.model_validate(payload)
        assert rehydrated.model_loglikelihoods == [97.74373]
        assert len(rehydrated.bmd_dist) == 3
        assert len(rehydrated.model_bmd_dist[0]) == 3
        assert rehydrated.model_parm_dist[0].shape == (3, 2)
        assert np.isnan(rehydrated.bmd_dist[1])
        assert np.isnan(rehydrated.model_bmd_dist[0][1])
        assert np.isnan(rehydrated.model_bmd_dist[0][2])
        assert np.isnan(rehydrated.model_parm_dist[0][1, 0])
        assert np.isnan(rehydrated.model_parm_dist[0][1, 1])
        assert np.isnan(rehydrated.model_parm_dist[0][2, 0])
        assert np.isnan(rehydrated.model_parm_dist[0][2, 1])

    def test_loud_ma_masks_paired_flat_parameter_rows_for_chains(self):
        bmd, parms = ContinuousModelAverageResult._apply_paired_valid_draw_mask(
            np.array([[0.1, 0.2], [0.3, 0.4]]),
            np.array([[1.0], [np.nan], [3.0], [np.inf]]),
        )

        np.testing.assert_array_equal(bmd, np.array([[0.1, np.nan], [0.3, np.nan]]))
        np.testing.assert_array_equal(parms, np.array([[1.0], [np.nan], [3.0], [np.nan]]))

    def test_loud_ma_paired_mask_edge_shapes(self):
        bmd, parms = ContinuousModelAverageResult._apply_paired_valid_draw_mask(
            np.array([], dtype=float),
            np.array([[1.0]], dtype=float),
        )
        assert bmd.size == 0
        np.testing.assert_array_equal(parms, np.array([[1.0]]))

        bmd, parms = ContinuousModelAverageResult._apply_paired_valid_draw_mask(
            np.array([0.1, 0.2, np.nan]),
            np.array([[1.0, 2.0], [np.nan, 3.0], [4.0, 5.0]]),
        )
        np.testing.assert_array_equal(bmd, np.array([0.1, np.nan, np.nan]))
        np.testing.assert_array_equal(
            parms,
            np.array([[1.0, 2.0], [np.nan, np.nan], [np.nan, np.nan]]),
        )

        bmd, parms = ContinuousModelAverageResult._apply_paired_valid_draw_mask(
            np.array([0.1, 0.2]),
            np.array([[1.0], [np.nan]]),
        )
        np.testing.assert_array_equal(bmd, np.array([0.1, np.nan]))
        np.testing.assert_array_equal(parms, np.array([[1.0], [np.nan]]))

        bmd, parms = ContinuousModelAverageResult._apply_paired_valid_draw_mask(
            np.array([0.1, 0.2]),
            np.array([[1.0], [2.0], [3.0]]),
        )
        np.testing.assert_array_equal(bmd, np.array([0.1, 0.2]))
        np.testing.assert_array_equal(parms, np.array([[1.0], [2.0], [3.0]]))

    def test_loud_draw_helpers_cover_chain_and_fallback_shapes(self):
        chains = [
            SimpleNamespace(BMD=np.array([1.0, 2.0]), parms=np.array([1.0, 2.0, 3.0, 4.0])),
            SimpleNamespace(BMD=np.array([3.0, 4.0]), parms=np.array([[5.0, 6.0], [7.0, 8.0]])),
        ]

        bmd, parms = ContinuousModelAverageResult._loud_draws(chains, n_chains=2)

        assert bmd.shape == (2, 2)
        assert parms.shape == (2, 2, 2)

        loud = SimpleNamespace(
            BMD=np.array([1.0, 2.0, 3.0, 4.0]),
            parms=np.array([[1.0, 2.0, 3.0, 4.0], [5.0, 6.0, 7.0, 8.0]]),
        )
        bmd, parms = ContinuousModelAverageResult._loud_draws(loud, n_chains=2)
        assert bmd.shape == (2, 2)
        assert parms.shape == (4, 2)

        result = SimpleNamespace(
            combinedLoudRes=SimpleNamespace(BMD=[]),
            loudRes=chains,
        )
        assert ContinuousModelAverageResult._combined_loud_result(result) is chains

    def test_continuous_sync_model_result_handles_empty_draws_with_existing_results(self):
        model = SimpleNamespace(
            settings=SimpleNamespace(alpha=0.05),
            results=SimpleNamespace(parameters="existing"),
            name=lambda: "Power",
        )
        result = ContinuousModelAverageResult(
            bmdl=0.1,
            bmd=0.2,
            bmdu=0.3,
            bmdl_y=0.0,
            bmd_y=0.0,
            bmdu_y=0.0,
            bmd_dist=np.array([]),
            priors=np.array([1.0]),
            posteriors=np.array([1.0]),
            model_bmd_dist=[np.array([])],
            model_parm_dist=[np.array([])],
            dr_x=np.array([0.0, 1.0]),
            dr_y=np.array([0.0, 1.0]),
        )

        # The empty-draw branch should reuse the existing parameter object before
        # later model attributes would be needed to finish syncing.
        try:
            result.sync_model_result(model, 0)
        except AttributeError:
            pass
        assert model.results.parameters == "existing"

    def test_json_safe_draws_preserves_supported_shapes(self):
        assert ContinuousModelAverageResult._json_safe_draws([]) == []
        assert ContinuousModelAverageResult._json_safe_draws([1.0, np.nan, np.inf]) == [
            1.0,
            None,
            None,
        ]
        assert ContinuousModelAverageResult._json_safe_draws(
            np.array([[1.0, np.nan], [2.0, np.inf]])
        ) == [[1.0, None], [2.0, None]]

    def test_reshape_flat_draws_leaves_uneven_chains_flat(self):
        draws = np.array([1.0, 2.0, 3.0])

        actual = ContinuousModelAverageResult._reshape_flat_draws(draws, n_chains=2)

        np.testing.assert_array_equal(actual, draws)
