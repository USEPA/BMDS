import numpy as np
import pytest

import pybmds


class TestMultitumor:
    @pytest.mark.parametrize("order", [(0, 1, 2, 3), (0, 2, 3, 1), (1, 3, 0, 2)])
    def test_combined_profile_bounds(self, order):
        datasets = [
            pybmds.DichotomousDataset(
                doses=[0, 100, 200, 400, 800], ns=[n] * 5, incidences=incidences
            )
            for n, incidences in [
                (50, [0, 1, 2, 5, 12]),
                (50, [0, 1, 3, 6, 18]),
                (25, [0, 0, 1, 5, 12]),
                (25, [0, 1, 4, 21, 24]),
            ]
        ]
        degrees = [1, 1, 1, 2]
        session = pybmds.Multitumor(
            [datasets[i] for i in order], degrees=[degrees[i] for i in order]
        )
        session.execute()

        # Independently profiled at a log-likelihood drop of 1.35277.
        result = session.results
        assert result.bmdl == pytest.approx(44.1835, abs=0.001)
        assert result.bmd == pytest.approx(60.9652, abs=0.001)
        assert result.bmdu == pytest.approx(70.4055, abs=0.001)

    @pytest.mark.parametrize("degree", [0, 1])
    def test_rejects_full_incidence_at_every_dose(self, mt_datasets, degree):
        saturated = pybmds.DichotomousDataset(
            doses=[0, 25, 75, 125],
            ns=[18, 19, 20, 21],
            incidences=[18, 19, 20, 21],
        )
        session = pybmds.Multitumor([mt_datasets[0], saturated], degrees=[0, degree])

        with pytest.raises(ValueError, match="100% incidence in every dose group"):
            session.execute()

    def test_execute(self, mt_datasets, rewrite_data_files, data_path):
        # Check base case where all datasets can be modeled
        degrees = [3, 0, 0]
        session = pybmds.Multitumor(
            mt_datasets, degrees=degrees, id=1, name="test", description="hello"
        )
        session.execute()

        # check text report
        text = session.text()
        assert len(text) > 0

        # check serialization
        session2 = session.serialize().deserialize()
        assert session.to_dict() == session2.to_dict()

        # check that individual models has slope factor and shown in text output
        assert session.models[0][0].results.slope_factor > 0
        assert "Slope Factor" in session.models[0][0].text()

        # dataframe
        df = session.to_df()
        assert "slope_factor" in df.columns
        df = session.params_df()
        df = session.datasets_df()

        # docx
        docx = session.to_docx(all_models=True, bmd_cdf_table=True)

        if rewrite_data_files:
            (data_path / "reports/multitumor.txt").write_text(text)
            df.to_excel(data_path / "reports/multitumor.xlsx", index=False)
            docx.save(data_path / "reports/multitumor.docx")

    def test_one_no_recommend(self, rewrite_data_files, data_path):
        # Check case where one dataset can be modeled, and one has no model recommendation
        datasets = [
            pybmds.DichotomousDataset(
                doses=[0, 25, 75, 125, 200],
                ns=[20, 20, 20, 20, 20],
                incidences=[0, 0, 1, 7, 11],
            ),
            pybmds.DichotomousDataset(
                doses=[0, 50, 100, 200, 400],
                ns=[100, 100, 100, 100, 100],
                incidences=[1, 68, 78, 88, 98],
            ),
        ]
        session = pybmds.Multitumor(datasets)
        session.execute()
        assert session.results.selected_model_indexes == [0, None]
        assert np.isclose(session.results.bmd, 37.69, atol=0.01)
        assert session.results.valid_result is True

        # check we can build reports w/ none
        text = session.text()
        df = session.to_df()
        docx = session.to_docx()

        if rewrite_data_files:
            (data_path / "reports/multitumor-no-selection.txt").write_text(text)
            df.to_excel(data_path / "reports/multitumor-no-selection.xlsx", index=False)
            docx.save(data_path / "reports/multitumor-no-selection.docx")

    def test_all_no_recommend(self):
        # Check case all datasets have no model recommendation
        datasets = [
            pybmds.DichotomousDataset(
                doses=[0, 50, 100, 200, 400],
                ns=[100, 100, 100, 100, 100],
                incidences=[1, 68, 78, 88, 98],
            )
        ]
        session = pybmds.Multitumor(datasets)
        session.execute()

        assert session.results.selected_model_indexes == [None]
        assert session.results.valid_result is False
