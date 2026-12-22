import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import pybmds
from pybmds.constants import BMDS_BLANK_VALUE, DistType, Models, PriorClass
from pybmds.reporting.styling import Report, write_bayesian_table


def assert_strict_json(payload):
    json.dumps(payload, allow_nan=False)


class TestSession:
    @staticmethod
    def _settings_table(docx):
        for table in docx.tables:
            if len(table.rows) > 0 and table.cell(0, 0).text == "Setting":
                return {row.cells[0].text: row.cells[1].text for row in table.rows}
        raise AssertionError("Settings table not found")

    @staticmethod
    def _stub_loud_report_sections(monkeypatch):
        def fig():
            return plt.figure()

        monkeypatch.setattr(pybmds.session, "write_bayesian_table", lambda *args, **kwargs: None)
        monkeypatch.setattr(pybmds.session, "plot_dr", lambda *args, **kwargs: None)
        monkeypatch.setattr(
            pybmds.session,
            "get_model_average_figures",
            lambda *args, **kwargs: {
                "posterior": fig(),
                "overlay": fig(),
                "bmd_summary": pd.DataFrame({"median": [1.23]}, index=["MA_BMD"]),
                "parameter_groups": [],
            },
        )

    def test_add_default_models_continuous_uses_legacy_defaults_for_non_loud_priors(
        self, cdataset3
    ):
        session = pybmds.Session(dataset=cdataset3)

        session.add_default_models({"priors": PriorClass.frequentist_restricted})

        model_types = [type(model) for model in session.models]
        assert len(session.models) == 7
        assert pybmds.models.continuous.Linear in model_types
        assert model_types.count(pybmds.models.continuous.Polynomial) == 2
        assert pybmds.models.continuous.MultiplicativeHill not in model_types
        assert pybmds.models.continuous.InverseExponential not in model_types
        assert pybmds.models.continuous.Lognormal not in model_types
        assert pybmds.models.continuous.ContinuousGamma not in model_types
        assert pybmds.models.continuous.LMS not in model_types

    def test_add_default_models_continuous_excludes_loud_only_models(self, cdataset3):
        session = pybmds.Session(dataset=cdataset3)

        session.add_default_models({"priors": PriorClass.bayesian_loud})

        model_types = {type(model) for model in session.models}
        assert len(session.models) == 4
        assert pybmds.models.continuous.Linear not in model_types
        assert pybmds.models.continuous.Polynomial not in model_types
        assert pybmds.models.continuous.MultiplicativeHill not in model_types
        assert pybmds.models.continuous.InverseExponential not in model_types
        assert pybmds.models.continuous.Lognormal not in model_types
        assert pybmds.models.continuous.ContinuousGamma not in model_types
        assert pybmds.models.continuous.LMS not in model_types

    def test_dichotomous(self, ddataset2, rewrite_data_files, data_path):
        # make sure serialize looks correct
        session1 = pybmds.Session(id=1, name="test", description="hello", dataset=ddataset2)
        session1.add_default_models()
        session1.execute_and_recommend()
        d = session1.to_dict()

        # spot check a few keys
        # -> dataset
        assert d["dataset"]["doses"] == [0.0, 50.0, 100.0, 150.0, 200.0]
        # -> models (with results)
        assert len(d["models"]) == 10
        assert list(d["models"][0].keys()) == ["name", "model_class", "settings", "results"]
        # -> models average
        assert d["model_average"] is None
        # -> models recommendation
        assert d["recommender"]["settings"]["enabled"] is True
        assert d["recommender"]["results"]["recommended_model_variable"] == "aic"
        assert d["selected"]["model_index"] is None

        # ensure we can convert back to a session from JSON serialization
        session2 = pybmds.Session.from_serialized(json.loads(json.dumps(d)))
        assert isinstance(session2, pybmds.Session)
        assert session2.dataset.doses == [0.0, 50.0, 100.0, 150.0, 200.0]
        assert len(session2.models) == 10
        assert session2.models[0].has_results is True

        # make sure we get the same result back after deserializing
        d1 = session1.serialize().model_dump()
        d2 = session2.serialize().model_dump()
        assert d1 == d2

        # dataframe
        df = session1.to_df()
        assert "slope_factor" not in df.columns

        # docx
        docx = session1.to_docx(session_inputs_table=True, all_models=True, bmd_cdf_table=True)

        if rewrite_data_files:
            df.to_excel(data_path / "reports/session-dichotomous.xlsx", index=False)
            docx.save(data_path / "reports/session-dichotomous.docx")

    @pytest.mark.parametrize(
        ("dataset_fixture", "expected_bmds", "expected_weights"),
        [
            pytest.param(
                "cidataset",
                (150.774890184, 346.178948879, 807.389975199),
                {
                    "Exponential 3 (CV)": 0.065010645435,
                    "Exponential 3 (NCV)": 0.045804722099,
                    "Exponential 3 (Lognormal)": 0.205216279467,
                    "Exponential 5 (CV)": 0.088096084631,
                    "Exponential 5 (NCV)": 0.099371090392,
                    "Exponential 5 (Lognormal)": 0.242636873629,
                    "Hill (CV)": 0.064194452415,
                    "Hill (NCV)": 0.058762278221,
                    "Power (CV)": 0.072102248845,
                    "Power (NCV)": 0.058805324865,
                },
                id="continuous-individual",
            ),
            pytest.param(
                "ddataset2",
                # Hill intercept prior has mean -3 and standard deviation 3.3.
                (56.564216855, 65.447684412, 74.164050703),
                {
                    "Hill": 0.016654683808,
                    "Gamma": 0.086259289512,
                    "Logistic": 0.075101838494,
                    "LogLogistic": 0.032664552573,
                    "LogProbit": 0.010813207192,
                    "Multistage 2": 0.000874698600,
                    "Probit": 0.310234945427,
                    "Quantal Linear": 0.0,
                    "Weibull": 0.467396784394,
                },
                id="dichotomous",
            ),
        ],
    )
    def test_default_loud_model_average_regression(
        self, request, dataset_fixture, expected_bmds, expected_weights
    ):
        session = pybmds.Session(dataset=request.getfixturevalue(dataset_fixture))
        session.add_default_bayesian_models(
            prior_class=PriorClass.bayesian_loud,
            settings={"seed": 421, "n_chains": 1, "samples": 5000, "burnin": 200},
        )
        session.execute()

        average = session.model_average
        results = average.results
        assert [model.name() for model in average.models] == list(expected_weights)
        assert all(model.bmdsRes.validResult for model in average.structs.result.models)
        n_models = len(average.models)
        tol = 0.005
        np.testing.assert_allclose(
            results.priors, np.full(n_models, 1 / n_models), rtol=tol, atol=tol
        )

        np.testing.assert_allclose(
            [results.bmdl, results.bmd, results.bmdu], expected_bmds, rtol=tol, atol=tol
        )
        np.testing.assert_allclose(
            results.posteriors, list(expected_weights.values()), rtol=tol, atol=tol
        )

    def test_dichotomous_ma(self, ddataset2, data_path, rewrite_data_files):
        # make sure serialize looks correct
        session1 = pybmds.Session(dataset=ddataset2)
        session1.add_default_bayesian_models()
        session1.add_model_averaging()
        session1.execute_and_recommend()
        d = session1.to_dict()

        if rewrite_data_files:
            (data_path / "reports/session-dichotomous.json").write_text(
                session1.serialize().model_dump_json()
            )

        # spot check a few keys
        assert d["dataset"]["doses"] == [0.0, 50.0, 100.0, 150.0, 200.0]
        assert len(d["models"]) == 9
        assert list(d["models"][0].keys()) == ["name", "model_class", "settings", "results"]
        assert d["model_average"]["model_indexes"] == [0, 1, 2, 3, 4, 5, 6, 7, 8]
        assert "bmd" in d["model_average"]["results"]

        # ensure we can convert back to a session
        session2 = pybmds.Session.from_serialized(json.loads(json.dumps(d)))
        assert isinstance(session2, pybmds.Session)
        assert session2.dataset.doses == [0.0, 50.0, 100.0, 150.0, 200.0]
        assert len(session2.models) == 9
        assert session2.models[0].has_results is True

        # make sure we get the same result back after deserializing
        d1 = session1.serialize().model_dump()
        d2 = session2.serialize().model_dump()
        assert d1 == d2

        # df/docx
        df = session1.to_df()
        docx = session1.to_docx(session_inputs_table=True, all_models=True, bmd_cdf_table=True)

        if rewrite_data_files:
            df.to_excel(data_path / "reports/session-dichotomous-ma.xlsx", index=False)
            docx.save(data_path / "reports/session-dichotomous-ma.docx")

    # def test_dichotomous_ma_loud(self, ddataset2):
    #     session = pybmds.Session(dataset=ddataset2)
    #     session.add_default_bayesian_models(prior_class=PriorClass.bayesian_loud)
    #     session.execute_and_recommend()
    #     assert session.model_average is not None

    @pytest.mark.parametrize(
        "weights, message",
        [
            ([1.1, 0], "between 0 and 1"),
            ([-0.1, 1], "between 0 and 1"),
            ([np.nan, 1], "finite"),
            ([np.inf, 0], "finite"),
            ([0.3, 0.4], "sum to 1"),
            ([0.6, 0.6], "sum to 1"),
        ],
    )
    def test_ma_rejects_invalid_probabilities(self, ddataset2, weights, message):
        session = pybmds.Session(ddataset2)
        for model in (Models.Logistic, Models.Probit):
            session.add_model(model, {"priors": PriorClass.bayesian})
        with pytest.raises(ValueError, match=message):
            session.add_model_averaging(weights=weights)

    def test_ma_rejects_zero_weights_after_filtering(self, cdataset2):
        session = pybmds.Session(cdataset2)
        session.add_model(Models.Linear)
        session.add_model(Models.Power, {"priors": PriorClass.bayesian_loud})
        # Linear is excluded from the continuous model average.
        session.add_model_averaging(weights=[1, 0])
        with pytest.raises(ValueError, match="at least one positive weight"):
            session.model_average.execute()

    @pytest.mark.parametrize(
        "continuous, priors",
        [
            (True, PriorClass.bayesian_loud),
            (False, PriorClass.bayesian_loud),
            (False, PriorClass.bayesian),
        ],
    )
    def test_ma_rejects_all_zero_weights(self, continuous, priors, cdataset2, ddataset2):
        session = pybmds.Session(cdataset2 if continuous else ddataset2)
        models = (Models.Power, Models.Hill) if continuous else (Models.Logistic, Models.Probit)
        settings = dict(priors=priors)
        if priors == PriorClass.bayesian_loud:
            settings.update(samples=1000, burnin=100, seed=421)
        for model in models:
            session.add_model(model, settings)

        with pytest.raises(ValueError, match="at least one positive weight"):
            session.add_model_averaging(weights=[0, 0])

        session.add_model_averaging(weights=[1, 0])
        session.execute()
        average = session.model_average
        np.testing.assert_array_equal(average.results.priors, average.results.posteriors)

        # Direct native callers can bypass session validation.
        for weights, message in (
            ([0, 0], "at least one positive weight"),
            ([1.1, 0], "between 0 and 1"),
            ([0.3, 0.4], "sum to 1"),
            ([0.6, 0.6], "sum to 1"),
        ):
            average.structs.average.modelPriors = weights
            with pytest.raises(ValueError, match=message):
                average.structs.execute()

    @pytest.mark.parametrize("mixed_type", [False, True])
    def test_ma_rejects_mixed_bmrs(self, cdataset3, ddataset2, mixed_type):
        for dataset, first, second, risk in (
            (cdataset3, Models.Power, Models.Hill, pybmds.ContinuousRiskType.RelativeDeviation),
            (ddataset2, Models.Logistic, Models.Probit, pybmds.DichotomousRiskType.AddedRisk),
        ):
            session = pybmds.Session(dataset=dataset)
            settings = {"priors": PriorClass.bayesian_loud, "bmr": 0.1}
            session.add_model(first, settings)
            override = {"bmr_type": risk} if mixed_type else {"bmr": 0.3}
            session.add_model(second, {**settings, **override})

            with pytest.raises(ValueError, match="same BMR type and value"):
                session.add_model_averaging()
            assert session.model_average is None

    def test_dichotomous_ma_rejects_mixed_priors(self, ddataset2):
        session = pybmds.Session(dataset=ddataset2)
        session.add_model(Models.Logistic, {"priors": PriorClass.bayesian})
        session.add_model(Models.Weibull, {"priors": PriorClass.bayesian_loud})

        with pytest.raises(ValueError, match="same prior_class|requires all models"):
            session.add_model_averaging()

    @pytest.mark.parametrize("continuous", [True, False], ids=["continuous", "dichotomous"])
    @pytest.mark.parametrize("option", ["waic", "bridge", "average"])
    def test_loud_model_prior_weighting(self, continuous, option):
        if continuous:
            dataset = pybmds.ContinuousDataset(
                doses=[0, 50, 100, 200, 400],
                ns=[200] * 5,
                means=[5.26, 5.56, 6.13, 8.24, 11.23],
                stdevs=[2.23, 2.37, 2.45, 2.64, 2.99],
            )
            models = [Models.Power, Models.ExponentialM3]
        else:
            dataset = pybmds.DichotomousDataset(
                doses=[0, 0.25, 0.5, 0.75, 1],
                ns=[20] * 5,
                incidences=[0, 3, 10, 15, 19],
            )
            models = [Models.Probit, Models.Logistic]

        session = pybmds.Session(dataset)
        settings = dict(priors=PriorClass.bayesian_loud, samples=1000, burnin=100, seed=421)
        if continuous:
            settings.update(disttype=DistType.normal, bmr=1)
        for model in models:
            session.add_model(model, settings)

        def execute(priors):
            session.add_model_averaging(weights=priors, weight_option=option)
            session.execute()
            return session.model_average

        def expected_component(scores, priors):
            scores = np.asarray(scores)
            assert np.isfinite(scores).all()
            assert (scores != BMDS_BLANK_VALUE).all()
            weights = np.exp(scores - scores.max()) * priors
            return weights / weights.sum()

        for priors in (None, np.array([0.8, 0.2])):
            average = execute(priors)
            expected_priors = np.full(2, 0.5) if priors is None else priors
            np.testing.assert_allclose(session.ma_weights, expected_priors)
            model_order = [session.models.index(model) for model in average.models]
            np.testing.assert_allclose(average.results.priors, expected_priors[model_order])
            report = Report.build_default()
            write_bayesian_table(report, session)
            prior_cells = report.document.tables[0].columns[1].cells[1:3]
            assert [cell.text for cell in prior_cells] == [str(prior) for prior in expected_priors]
            score_components = []
            if option in ("waic", "average"):
                score_components.append(average.results.model_waics)
            if option in ("bridge", "average"):
                factors = [
                    model.combinedLoudRes.int_factor for model in average.structs.result.models
                ]
                score_components.append(factors)
                if not continuous:
                    assert average.results.model_int_factors == factors
            else:
                assert all(
                    model.combinedLoudRes.int_factor == BMDS_BLANK_VALUE
                    for model in average.structs.result.models
                )
                if not continuous:
                    assert average.results.model_int_factors == []
            expected = np.mean(
                [expected_component(scores, average.results.priors) for scores in score_components],
                axis=0,
            )
            np.testing.assert_allclose(average.results.posteriors, expected)
            np.testing.assert_array_equal(
                average.results.posteriors, average.structs.result.post_probs
            )
            if priors is None and option == "bridge":
                weights = average.results.posteriors.copy()
                draws = average.structs.result.bmd_dist
                assert len(draws) > 0
                repeated = execute(priors)
                np.testing.assert_array_equal(repeated.results.posteriors, weights)
                np.testing.assert_array_equal(repeated.structs.result.bmd_dist, draws)
                np.testing.assert_array_equal(
                    [model.combinedLoudRes.int_factor for model in repeated.structs.result.models],
                    factors,
                )
            if priors is not None:
                equal_prior_weights = np.mean(
                    [expected_component(scores, np.full(2, 0.5)) for scores in score_components],
                    axis=0,
                )
                assert not np.allclose(average.results.posteriors, equal_prior_weights)

        for selected_session_index in range(2):
            average = execute(np.eye(2)[selected_session_index])
            selected = average.models.index(session.models[selected_session_index])
            expected = np.zeros(2)
            expected[selected] = 1
            np.testing.assert_array_equal(average.results.priors, expected)
            np.testing.assert_array_equal(average.results.posteriors, expected)
            np.testing.assert_array_equal(average.structs.result.post_probs, expected)
            component = average.structs.result.models[selected]
            np.testing.assert_array_equal(
                average.structs.result.bmd_dist, component.combinedLoudRes.BMD
            )
            assert (average.results.bmdl, average.results.bmd, average.results.bmdu) == (
                component.bmdsRes.BMDL,
                component.bmdsRes.BMD,
                component.bmdsRes.BMDU,
            )

        restored = pybmds.Session.from_serialized(session.to_dict(include_loud_draws=False))
        assert restored.weight_option == session.weight_option
        np.testing.assert_array_equal(restored.ma_weights, session.ma_weights)
        np.testing.assert_array_equal(
            restored.model_average.results.posteriors, session.model_average.results.posteriors
        )

    def test_dichotomous_loud_settings_table_includes_modeling_type_and_weight_option(
        self, ddataset2, monkeypatch
    ):
        self._stub_loud_report_sections(monkeypatch)
        session = pybmds.Session(dataset=ddataset2)
        session.add_default_bayesian_models(
            prior_class=PriorClass.bayesian_loud, weight_option="bridge_sampling"
        )

        docx = session.to_docx(session_inputs_table=True, citation=False)
        settings = self._settings_table(docx)

        assert settings["Modeling Type"] == "Bayesian LOUD"
        assert settings["Weight Option"] == "Bridge Sampling"

    def test_continuous_loud_settings_table_includes_modeling_type_and_weight_option(
        self, cdataset3, monkeypatch
    ):
        self._stub_loud_report_sections(monkeypatch)
        session = pybmds.Session(dataset=cdataset3)
        session.add_model(
            Models.Power, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model(
            Models.Hill, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model_averaging(weight_option=1)

        docx = session.to_docx(session_inputs_table=True, citation=False)
        settings = self._settings_table(docx)

        assert settings["Modeling Type"] == "Bayesian LOUD"
        assert settings["Weight Option"] == "WAIC"

    def test_dichotomous_loud_ma_docx_includes_loud_diagnostics(self, ddataset2, monkeypatch):
        session = pybmds.Session(dataset=ddataset2)
        session.add_default_bayesian_models(prior_class=PriorClass.bayesian_loud)

        def fake_get_model_average_figures(
            _session, compressed=True, parameter_visualizations=True, parameter_tables=True
        ):
            assert _session is session

            def fig():
                return plt.figure()

            return {
                "posterior": fig(),
                "overlay": fig(),
                "bmd_summary": pd.DataFrame({"median": [1.23]}, index=["MA_BMD"]),
                "parameter_groups": [],
            }

        monkeypatch.setattr(
            pybmds.session, "get_model_average_figures", fake_get_model_average_figures
        )
        monkeypatch.setattr(pybmds.session, "write_bayesian_table", lambda *args, **kwargs: None)
        monkeypatch.setattr(pybmds.session, "plot_dr", lambda *args, **kwargs: None)

        docx = session.to_docx(citation=False, bmd_cdf_table=False)
        paragraph_text = [paragraph.text for paragraph in docx.paragraphs]

        assert "Model Averaging Diagnostics (LOUD)" in paragraph_text
        assert "Posterior distribution of model-averaged BMD" in paragraph_text
        assert "Overlay of model-specific and model-averaged BMD distributions" in paragraph_text
        assert "Summary statistics for BMD and model-averaged BMD" in paragraph_text

    def test_dichotomous_bayesian_ma_docx_does_not_include_loud_diagnostics(
        self, ddataset2, monkeypatch
    ):
        session = pybmds.Session(dataset=ddataset2)
        session.add_default_bayesian_models(prior_class=PriorClass.bayesian)

        monkeypatch.setattr(pybmds.session, "write_bayesian_table", lambda *args, **kwargs: None)
        monkeypatch.setattr(pybmds.session, "plot_dr", lambda *args, **kwargs: None)

        docx = session.to_docx(citation=False, bmd_cdf_table=False)
        paragraph_text = [paragraph.text for paragraph in docx.paragraphs]

        assert "Model Averaging Diagnostics (LOUD)" not in paragraph_text

    def test_continuous_ma(self, cdataset3, data_path, rewrite_data_files):
        # make sure serialize looks correct
        session1 = pybmds.Session(dataset=cdataset3)
        session1.add_default_bayesian_models()
        session1.add_model_averaging()
        session1.execute_and_recommend()
        d = session1.to_dict()

        if rewrite_data_files:
            (data_path / "reports/session-continuous.json").write_text(
                session1.serialize().model_dump_json()
            )

        # spot check a few keys
        assert d["dataset"]["doses"] == [0, 0.125, 0.25, 0.5, 1.0]
        assert len(d["models"]) == 10
        assert list(d["models"][0].keys()) == ["name", "model_class", "settings", "results"]
        assert d["model_average"]["model_indexes"] == [4, 5, 6, 7, 8, 9, 2, 3, 0, 1]
        assert "bmd" in d["model_average"]["results"]

        # ensure we can convert back to a session
        session2 = pybmds.Session.from_serialized(json.loads(json.dumps(d)))
        assert isinstance(session2, pybmds.Session)
        assert session2.dataset.doses == [0, 0.125, 0.25, 0.5, 1.0]
        assert len(session2.models) == 10
        assert session2.models[0].has_results is True

        # make sure we get the same result back after deserializing
        d1 = session1.serialize().model_dump()
        d2 = session2.serialize().model_dump()
        assert d1 == d2

        # df/docx
        df = session1.to_df()
        docx = session1.to_docx(session_inputs_table=True, all_models=True, bmd_cdf_table=False)

        if rewrite_data_files:
            df.to_excel(data_path / "reports/session-continuous-ma.xlsx", index=False)
            docx.save(data_path / "reports/session-continuous-ma.docx")

    def test_continuous_ma_rejects_bayesian_priors(self, cdataset3):
        session = pybmds.Session(dataset=cdataset3)

        # Add eligible continuous models with "regular" bayesian priors
        session.add_model(
            Models.Power, {"disttype": DistType.normal, "priors": PriorClass.bayesian}
        )
        session.add_model(Models.Hill, {"disttype": DistType.normal, "priors": PriorClass.bayesian})

        with pytest.raises(ValueError, match=r"Continuous model averaging requires.*bayesian_loud"):
            session.add_model_averaging()

    def test_continuous_ma_allows_bayesian_loud_priors(self, cdataset3):
        session = pybmds.Session(dataset=cdataset3)

        session.add_model(
            Models.Power, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model(
            Models.Hill, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )

        session.add_model_averaging()
        session.execute_and_recommend()
        d = session.to_dict()

        assert session.model_average is not None
        assert "bmd" in d["model_average"]["results"]

    def test_continuous_ma_manual_models_keep_hill_with_efsa_models(self, cdataset3, monkeypatch):
        session = pybmds.Session(dataset=cdataset3)
        session.add_model(
            Models.Power, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model(
            Models.Hill, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model(
            Models.Power, {"disttype": DistType.normal_ncv, "priors": PriorClass.bayesian_loud}
        )
        session.add_model(
            Models.Hill, {"disttype": DistType.normal_ncv, "priors": PriorClass.bayesian_loud}
        )
        session.add_model(
            Models.LMS2, {"disttype": DistType.normal_ncv, "priors": PriorClass.bayesian_loud}
        )
        session.add_model(
            Models.InverseExponential,
            {"disttype": DistType.normal_ncv, "priors": PriorClass.bayesian_loud},
        )
        session.add_model_averaging()
        session.execute()

        assert [model.name() for model in session.model_average.models] == [
            "Hill (CV)",
            "Hill (NCV)",
            "Power (CV)",
            "Power (NCV)",
            "Inverse Exponential (NCV)",
            "LMS 2-Stage (NCV)",
        ]
        assert len(session.model_average.results.priors) == len(session.model_average.models)
        assert len(session.model_average.results.posteriors) == len(session.model_average.models)
        idata = pybmds.plotting.LOUD.model_average_to_inferencedata(session)
        assert list(idata.posterior.coords["model"].values) == [
            "Hill (CV)",
            "Hill (NCV)",
            "Power (CV)",
            "Power (NCV)",
            "Inverse Exponential (NCV)",
            "LMS 2-Stage (NCV)",
        ]

        def fake_get_model_average_figures(
            _session, compressed=True, parameter_visualizations=True, parameter_tables=True
        ):
            assert _session is session

            def fig():
                return plt.figure()

            return {
                "posterior": fig(),
                "overlay": fig(),
                "bmd_summary": pd.DataFrame({"median": [1.23]}, index=["MA_BMD"]),
                "parameter_groups": [],
                "alpha": 0.05,
                "hdi_prob": 0.9,
            }

        monkeypatch.setattr(
            pybmds.session, "get_model_average_figures", fake_get_model_average_figures
        )

        docx = session.to_docx(citation=False)
        bayesian_table = next(
            table
            for table in docx.tables
            if table.rows[0].cells[0].text == "Model"
            and table.rows[0].cells[1].text == "Prior Weights"
        )

        assert bayesian_table.cell(1, 1).text != "-"
        assert bayesian_table.cell(2, 1).text != "-"
        assert bayesian_table.cell(3, 1).text != "-"
        assert bayesian_table.cell(4, 1).text != "-"
        assert bayesian_table.cell(5, 1).text != "-"
        assert bayesian_table.cell(6, 1).text != "-"

    def test_continuous_ma_syncs_loud_per_model_results_back_to_models(self, cdataset3):
        session = pybmds.Session(dataset=cdataset3)
        session.add_model(
            Models.Power, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model(
            Models.Hill, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model(
            Models.LMS2, {"disttype": DistType.normal_ncv, "priors": PriorClass.bayesian_loud}
        )
        session.add_model(
            Models.InverseExponential,
            {"disttype": DistType.normal_ncv, "priors": PriorClass.bayesian_loud},
        )
        session.add_model_averaging()
        session.execute()

        loud_lookup = {
            model.name(): session.model_average.results.model_summary(idx, model.settings.alpha)
            for idx, model in enumerate(session.model_average.models)
        }
        p_value_lookup = {
            model.name(): session.model_average.results.model_p_values[idx]
            for idx, model in enumerate(session.model_average.models)
        }

        for model in session.models:
            assert model.has_results is True
            assert "Model has not successfully executed" not in model.text()
            assert "Model Parameters:" in model.text()

            summary = loud_lookup[model.name()]
            assert model.results.bmdl == pytest.approx(summary.bmdl)
            assert model.results.bmd == pytest.approx(summary.bmd)
            assert model.results.bmdu == pytest.approx(summary.bmdu)
            assert model.results.summary_p_value == pytest.approx(p_value_lookup[model.name()])
            assert len(model.results.fit.bmd_dist) > 0
            assert len(model.results.parameters.names) == len(model.results.parameters.values)
            assert len(model.results.parameters.names) == len(model.results.parameters.se)
            assert np.isfinite(model.results.plotting.dr_y).all()
            assert np.unique(model.results.plotting.dr_y).size > 1

    def test_loud_session_to_dict_can_exclude_raw_draws(self, cdataset3):
        session = pybmds.Session(dataset=cdataset3)
        settings = {
            "disttype": DistType.normal,
            "priors": PriorClass.bayesian_loud,
            "n_chains": 1,
            "samples": 2500,
            "burnin": 100,
            "seed": 0,
        }
        session.add_model(Models.Power, settings)
        session.add_model(Models.ExponentialM3, settings)
        session.add_model_averaging()
        session.execute()

        full = session.to_dict()
        trimmed = session.to_dict(include_loud_draws=False)
        assert_strict_json(full)
        assert_strict_json(trimmed)

        assert full["model_average"]["results"]["bmd_dist"]
        assert full["model_average"]["results"]["model_bmd_dist"]
        assert full["model_average"]["results"]["model_parm_dist"]
        assert full["models"][0]["results"]["fit"]["bmd_dist"]

        assert trimmed["model_average"]["results"]["bmd_dist"] == []
        assert trimmed["model_average"]["results"]["model_bmd_dist"] == []
        assert trimmed["model_average"]["results"]["model_parm_dist"] == []
        assert trimmed["models"][0]["results"]["fit"]["bmd_dist"] == [[], []]

    def test_to_df_maps_model_average_weights_by_model_identity(self, cdataset3):
        session = pybmds.Session(dataset=cdataset3)
        session.add_model(
            Models.Power, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model(
            Models.Hill, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model_averaging()
        session.execute()

        ma = session.model_average
        assert ma is not None
        ma.models = [session.models[1], session.models[0]]
        ma.results = ma.results.model_copy(
            update={
                "priors": np.array([0.25, 0.75]),
                "posteriors": np.array([0.4, 0.6]),
            }
        )

        df = session.to_df()

        by_name = df.set_index("model_name")
        assert by_name.loc["Hill (CV)", "model_prior"] == pytest.approx(0.25)
        assert by_name.loc["Hill (CV)", "model_posterior"] == pytest.approx(0.4)
        assert by_name.loc["Power (CV)", "model_prior"] == pytest.approx(0.75)
        assert by_name.loc["Power (CV)", "model_posterior"] == pytest.approx(0.6)

    def test_continuous_ma_default_include_extended_excludes_existing_hill(self, cdataset3):
        session = pybmds.Session(dataset=cdataset3)
        session.add_model(
            Models.Hill, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )

        session.add_default_bayesian_models(
            include_extended=True,
            model_average=False,
            prior_class=PriorClass.bayesian_loud,
        )
        session.add_model_averaging()

        assert "Hill (CV)" in [model.name() for model in session.models]
        assert "Hill (CV)" not in [model.name() for model in session.model_average.models]

    def test_to_docx_all_models_skips_cdf_for_unsuccessful_models(self, cdataset3, monkeypatch):
        session = pybmds.Session(dataset=cdataset3)
        session.add_default_bayesian_models(
            include_extended=True,
            model_average=False,
            prior_class=PriorClass.bayesian_loud,
        )
        session.execute()

        unsuccessful_model = session.models[-1]
        unsuccessful_model.results = None
        monkeypatch.setattr(
            unsuccessful_model,
            "cdf_plot",
            lambda: pytest.fail("CDF plot should not be generated for an unsuccessful model"),
        )

        docx = session.to_docx(citation=False, all_models=True, bmd_cdf_table=True)

        assert docx is not None

    def test_continuous_loud_docx_reporting_spacing(self, cdataset3, monkeypatch):
        session = pybmds.Session(dataset=cdataset3)
        session.add_model(
            Models.Power, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model(
            Models.Hill, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model_averaging()
        session.execute()

        def fake_get_model_average_figures(
            _session, compressed=True, parameter_visualizations=True, parameter_tables=True
        ):
            assert _session is session

            def fig():
                return plt.figure()

            return {
                "posterior": fig(),
                "overlay": fig(),
                "bmd_summary": pd.DataFrame(
                    {
                        "median": [1.23],
                        "eti_5%": [1.0],
                        "eti_95%": [1.5],
                        "r_hat": [1.0],
                        "ess_bulk": [90.0],
                        "ess_tail": [80.0],
                    },
                    index=["MA_BMD"],
                ),
                "parameter_groups": [
                    {
                        "name": "Power",
                        "summary": pd.DataFrame(
                            {
                                "Model": ["CV", "NCV"],
                                "Parameter": ["g", "rho"],
                                "median": [1.23, 2.34],
                                "r_hat": [1.0, 1.0],
                                "ess_bulk": [90.0, 88.0],
                                "ess_tail": [80.0, 79.0],
                            }
                        ),
                        "trace_figure": fig(),
                    }
                ],
                "alpha": 0.05,
                "hdi_prob": 0.9,
            }

        monkeypatch.setattr(
            pybmds.session, "get_model_average_figures", fake_get_model_average_figures
        )

        docx = session.to_docx(citation=False, bmd_cdf_table=False)
        spacing_by_text = {
            paragraph.text: paragraph.paragraph_format.space_before.pt
            if paragraph.paragraph_format.space_before is not None
            else None
            for paragraph in docx.paragraphs
        }

        assert spacing_by_text["Model Averaging Diagnostics (LOUD)"] == 6.0
        assert spacing_by_text["Posterior distribution of model-averaged BMD"] == 6.0
        assert (
            spacing_by_text["Overlay of model-specific and model-averaged BMD distributions"] == 6.0
        )
        assert spacing_by_text["Summary statistics for BMD and model-averaged BMD"] == 6.0
        assert spacing_by_text["Power model parameters"] == 6.0
        assert "Power model parameter visualizations" not in spacing_by_text

    def test_continuous_loud_docx_uses_model_gof_values(self, cdataset3):
        session = pybmds.Session(dataset=cdataset3)
        session.add_model(
            Models.Power, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model(
            Models.Hill, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model_averaging()
        session.execute()

        docx = session.to_docx(citation=False, all_models=True, bmd_cdf_table=False)
        bayesian_table = next(
            table
            for table in docx.tables
            if table.rows[0].cells[0].text == "Model"
            and table.rows[0].cells[1].text == "Prior Weights"
        )

        for row in bayesian_table.rows[1:3]:
            assert row.cells[6].text != "-"
            assert row.cells[7].text != "-"

        text = "\n".join(paragraph.text for paragraph in docx.paragraphs)
        assert "Log-Likelihood" in text
        assert any("Log-Likelihood" in line and "-" in line for line in text.splitlines())
        assert "Model Fitted Mean" in text
        assert "Model Fitted SD" in text
        assert "-9999" not in text

    def test_continuous_ma_to_df_handles_models_without_toi_tests(self, cdataset3):
        session = pybmds.Session(dataset=cdataset3)
        session.add_model(
            pybmds.Models.ExponentialM3,
            {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud},
        )
        session.add_model(
            pybmds.Models.MultiplicativeHill,
            {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud},
        )
        session.add_model(
            pybmds.Models.ExponentialM3,
            {"disttype": DistType.normal_ncv, "priors": PriorClass.bayesian_loud},
        )
        session.add_model(
            pybmds.Models.MultiplicativeHill,
            {"disttype": DistType.normal_ncv, "priors": PriorClass.bayesian_loud},
        )
        session.add_model(
            pybmds.Models.LMS2,
            {"disttype": DistType.normal_ncv, "priors": PriorClass.bayesian_loud},
        )
        session.add_model_averaging()
        session.execute()

        df = session.to_df()

        blank = pybmds.constants.BMDS_BLANK_VALUE
        mh_row = df[df.model_name.str.startswith("Multiplicative Hill")].iloc[0]
        lms_row = df[df.model_name.str.startswith("LMS 2-Stage")].iloc[0]

        assert mh_row.p_value1 == blank
        assert mh_row.p_value4 == blank
        assert mh_row.model_dof == blank
        assert lms_row.p_value1 == blank
        assert lms_row.p_value4 == blank
        assert lms_row.model_dof == blank

    def test_to_docx_can_include_grouped_parameter_visualizations(self, monkeypatch, cdataset3):
        session = pybmds.Session(dataset=cdataset3)
        session.add_model(
            Models.Power, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model(
            Models.Hill, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model_averaging()
        session.execute()

        def fake_get_model_average_figures(
            _session, compressed=True, parameter_visualizations=True, parameter_tables=True
        ):
            def fig():
                return plt.figure()

            return {
                "posterior": fig(),
                "overlay": fig(),
                "bmd_summary": pd.DataFrame({"median": [1.23]}, index=["MA_BMD"]),
                "parameter_groups": [
                    {
                        "name": "Power",
                        "summary": pd.DataFrame(
                            {
                                "Model": ["CV"],
                                "Parameter": ["g"],
                                "median": [1.23],
                                "r_hat": [1.0],
                                "ess_bulk": [90.0],
                                "ess_tail": [80.0],
                            }
                        ),
                        "trace_figure": fig(),
                    }
                ],
                "alpha": 0.05,
                "hdi_prob": 0.9,
            }

        monkeypatch.setattr(
            pybmds.session, "get_model_average_figures", fake_get_model_average_figures
        )

        docx = session.to_docx(citation=False, parameter_visualizations=True)
        paragraph_text = [paragraph.text for paragraph in docx.paragraphs]

        assert "Power model parameters" in paragraph_text
        assert "Power model parameter visualizations" in paragraph_text

    def test_to_docx_can_expand_loud_parameters_by_model(self, monkeypatch, cdataset3):
        session = pybmds.Session(dataset=cdataset3)
        session.add_model(
            Models.Power, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model(
            Models.Power, {"disttype": DistType.normal_ncv, "priors": PriorClass.bayesian_loud}
        )
        session.add_model_averaging()
        session.execute()

        def fake_get_model_average_figures(
            _session, compressed=True, parameter_visualizations=True, parameter_tables=True
        ):
            assert compressed is False

            def fig():
                return plt.figure()

            return {
                "posterior": fig(),
                "overlay": fig(),
                "bmd_summary": pd.DataFrame({"median": [1.23]}, index=["MA_BMD"]),
                "parameter_groups": [
                    {
                        "name": "Power CV",
                        "summary": pd.DataFrame({"Model": ["CV"], "Parameter": ["g"]}),
                        "trace_figure": fig(),
                    },
                    {
                        "name": "Power NCV",
                        "summary": pd.DataFrame({"Model": ["NCV"], "Parameter": ["g"]}),
                        "trace_figure": fig(),
                    },
                ],
                "alpha": 0.05,
                "hdi_prob": 0.9,
            }

        monkeypatch.setattr(
            pybmds.session, "get_model_average_figures", fake_get_model_average_figures
        )

        docx = session.to_docx(
            citation=False,
            parameter_visualizations=True,
            compressed=False,
        )
        paragraph_text = [paragraph.text for paragraph in docx.paragraphs]

        assert "Power CV model parameters" in paragraph_text
        assert "Power NCV model parameters" in paragraph_text
        assert "Power CV model parameter visualizations" in paragraph_text
        assert "Power NCV model parameter visualizations" in paragraph_text

    def test_to_docx_can_hide_parameter_tables(self, monkeypatch, cdataset3):
        session = pybmds.Session(dataset=cdataset3)
        session.add_model(
            Models.Power, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model_averaging()
        session.execute()

        def fake_get_model_average_figures(
            _session, compressed=True, parameter_visualizations=True, parameter_tables=True
        ):
            def fig():
                return plt.figure()

            return {
                "posterior": fig(),
                "overlay": fig(),
                "bmd_summary": pd.DataFrame({"median": [1.23], "r_hat": [1.0]}, index=["MA_BMD"]),
                "parameter_groups": [
                    {
                        "name": "Power",
                        "summary": pd.DataFrame({"Model": ["CV"], "Parameter": ["g"]}),
                        "trace_figure": fig(),
                    }
                ],
                "alpha": 0.05,
                "hdi_prob": 0.9,
            }

        monkeypatch.setattr(
            pybmds.session, "get_model_average_figures", fake_get_model_average_figures
        )

        docx = session.to_docx(citation=False, parameter_tables=False)
        paragraph_text = [paragraph.text for paragraph in docx.paragraphs]

        assert "Power model parameters" not in paragraph_text

    def test_continuous_manual_models_use_disttype_in_default_names(self, cdataset3):
        session = pybmds.Session(dataset=cdataset3)
        session.add_model(
            pybmds.Models.Power,
            {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud},
        )
        session.add_model(
            pybmds.Models.Hill,
            {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud},
        )
        session.add_model(
            pybmds.Models.Power,
            {"disttype": DistType.normal_ncv, "priors": PriorClass.bayesian_loud},
        )
        session.add_model(
            pybmds.Models.Hill,
            {"disttype": DistType.normal_ncv, "priors": PriorClass.bayesian_loud},
        )

        assert [model.name() for model in session.models] == [
            "Power (CV)",
            "Hill (CV)",
            "Power (NCV)",
            "Hill (NCV)",
        ]

    def test_continuous_cma_with_efsa(self, cdataset3):
        session = pybmds.Session(dataset=cdataset3)

        session.add_default_bayesian_models(include_extended=True)
        assert getattr(session, "models", None) is not None
        assert len(session.models) > 0, "No models were added to the session"

        session.add_model_averaging()

        ma = session.model_average
        assert session.model_average is not None, "model_average was not created"
        ma = session.model_average

        assert getattr(ma, "models", None) is not None, "model_average.models is missing"
        assert len(ma.models) > 0, "model_average has no models"

        from pybmds.constants import DistType

        seen = {}
        for m in ma.models:
            seen.setdefault(m.__class__.__name__, set()).add(m.settings.disttype)

        # Spot-check one EFSA model
        assert "MultiplicativeHill" in seen, f"MultiplicativeHill not found; saw: {sorted(seen)}"
        assert seen["MultiplicativeHill"] == {
            DistType.normal,
            DistType.normal_ncv,
            DistType.log_normal,
        }, f"MultiplicativeHill disttypes wrong: {seen['MultiplicativeHill']}"

        # BMDS models must still be present
        assert "Power" in seen, f"Power not found; saw: {sorted(seen)}"
        assert "ExponentialM3" in seen, f"ExponentialM3 not found; saw: {sorted(seen)}"

    def test_nested_dichotomous(self, nd_dataset4, rewrite_data_files, data_path):
        session = pybmds.Session(dataset=nd_dataset4)
        session.add_default_models()
        session.execute_and_recommend()

        # check serialization
        d = session.to_dict()
        session2 = session.from_serialized(d)
        assert session.to_dict() == session2.to_dict()

        # dataframe
        df = session.to_df()

        # docx
        docx = session.to_docx(session_inputs_table=True, all_models=True)

        if rewrite_data_files:
            df.to_excel(data_path / "reports/session-nested-dichotomous.xlsx", index=False)
            docx.save(data_path / "reports/session-nested-dichotomous.docx")

    def test_dll_version(self, ddataset2):
        session = pybmds.Session(dataset=ddataset2)
        version = session.dll_version()
        assert isinstance(version, str)
        assert int(version.split(".")[0]) >= 24  # assume dll in format "YY.MM..."


class TestSessionPlot:
    @pytest.mark.mpl_image_compare
    def test_dichotomous_colorize(self, ddataset):
        session = pybmds.Session(dataset=ddataset)
        session.add_model(Models.Weibull)
        session.add_model(Models.Logistic)
        session.execute()
        return session.plot(colorize=True)

    @pytest.mark.mpl_image_compare
    def test_dichotomous(self, ddataset):
        session = pybmds.Session(dataset=ddataset)
        session.add_model(Models.Weibull)
        session.add_model(Models.Logistic)
        session.execute()
        return session.plot(colorize=False)

    @pytest.mark.mpl_image_compare
    def test_dichotomous_bayesian_colorize(self, ddataset):
        session = pybmds.Session(dataset=ddataset)
        session.add_model(Models.Weibull, {"priors": PriorClass.bayesian})
        session.add_model(Models.Logistic, {"priors": PriorClass.bayesian})
        session.execute()
        return session.plot(colorize=True)

    @pytest.mark.mpl_image_compare
    def test_dichotomous_bayesian(self, ddataset):
        session = pybmds.Session(dataset=ddataset)
        session.add_model(Models.Weibull, {"priors": PriorClass.bayesian})
        session.add_model(Models.Logistic, {"priors": PriorClass.bayesian})
        session.execute()
        return session.plot(colorize=False)

    @pytest.mark.mpl_image_compare
    def test_dichotomous_ma_colorize(self, ddataset):
        session = pybmds.Session(dataset=ddataset)
        session.add_model(Models.Weibull, {"priors": PriorClass.bayesian})
        session.add_model(Models.Logistic, {"priors": PriorClass.bayesian})
        session.add_model_averaging()
        session.execute()
        return session.plot(colorize=True)

    @pytest.mark.mpl_image_compare
    def test_dichotomous_ma(self, ddataset):
        session = pybmds.Session(dataset=ddataset)
        session.add_model(Models.Weibull, {"priors": PriorClass.bayesian})
        session.add_model(Models.Logistic, {"priors": PriorClass.bayesian})
        session.add_model_averaging()
        session.execute()
        return session.plot(colorize=False)

    @pytest.mark.mpl_image_compare
    def test_continuous_ma_colorize(self, cdataset3):
        session = pybmds.Session(dataset=cdataset3)
        session.add_model(
            pybmds.Models.Power, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model(
            pybmds.Models.Hill, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model_averaging()
        session.execute()
        return session.plot(colorize=True)

    @pytest.mark.mpl_image_compare
    def test_continuous_ma(self, cdataset3):
        session = pybmds.Session(dataset=cdataset3)
        session.add_model(
            pybmds.Models.Power, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model(
            pybmds.Models.Hill, {"disttype": DistType.normal, "priors": PriorClass.bayesian_loud}
        )
        session.add_model_averaging()
        session.execute()
        return session.plot(colorize=False)

    def test_continuous_ma_skips_blank_individual_model_curve(self):
        dataset = pybmds.ContinuousDataset(
            doses=[0, 25, 100, 400],
            ns=[48, 47, 49, 46],
            means=[430.6, 431.2, 426.5, 412],
            stdevs=[28.4, 25, 30, 30.6],
        )
        session = pybmds.Session(dataset=dataset)
        session.add_default_bayesian_models(
            include_extended=True,
            weight_option=1,
            settings=dict(
                n_chains=4,
                samples=2500,
                burnin=200,
                seed=0,
                bmr_type=pybmds.ContinuousRiskType.RelativeDeviation,
                bmr=0.1,
            ),
        )
        session.execute()

        # A finite negative response is valid. Only missing or nonfinite values invalidate a curve.
        valid, blank, missing_params = session.models[:3]
        valid.results.plotting.dr_y[-1] = -1.0
        blank.results.plotting.dr_y[-1] = BMDS_BLANK_VALUE
        missing_params.results.parameters.values[0] = BMDS_BLANK_VALUE

        fig = session.plot(colorize=False)
        curves = [line.get_ydata(orig=False) for line in fig.gca().lines]

        assert any(np.array_equal(y, valid.results.plotting.dr_y) for y in curves)
        assert not any(np.array_equal(y, missing_params.results.plotting.dr_y) for y in curves)
        assert all(np.isfinite(y).all() and BMDS_BLANK_VALUE not in y for y in curves)

    @pytest.mark.mpl_image_compare
    def test_continuous_colorize(self, cdataset):
        session = pybmds.Session(dataset=cdataset)
        session.add_model(Models.Linear)
        session.add_model(Models.ExponentialM3)
        session.execute()
        return session.plot(colorize=True)

    @pytest.mark.mpl_image_compare
    def test_continuous(self, cdataset):
        session = pybmds.Session(dataset=cdataset)
        session.add_model(Models.Linear)
        session.add_model(Models.ExponentialM3)
        session.execute()
        return session.plot(colorize=False)

    @pytest.mark.mpl_image_compare
    def test_continuous_individual_colorize(self, cidataset):
        session = pybmds.Session(dataset=cidataset)
        session.add_model(Models.Linear)
        session.add_model(Models.ExponentialM3)
        session.execute()
        return session.plot(colorize=True)

    @pytest.mark.mpl_image_compare
    def test_continuous_individual(self, cidataset):
        session = pybmds.Session(dataset=cidataset)
        session.add_model(Models.Linear)
        session.add_model(Models.ExponentialM3)
        session.execute()
        return session.plot(colorize=False)
