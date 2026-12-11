import numpy as np
import pytest

from pybmds.constants import DistType
from pybmds.models import continuous
from pybmds.types.continuous import ContinuousRiskType


class TestBmdModelContinuousIndividual:
    def test_increasing(self, cidataset):
        for Model in [
            continuous.ExponentialM3,
            continuous.ExponentialM5,
            continuous.Power,
            continuous.Hill,
            continuous.Linear,
            continuous.Polynomial,
        ]:
            result = Model(cidataset).execute()
            assert result.has_completed and result.bmd > 0, Model.__name__

    def test_lognormal_gof_uses_individual_log_responses(self, cidataset):
        model = continuous.ExponentialM5(
            cidataset,
            dict(
                disttype=DistType.log_normal,
                bmr_type=ContinuousRiskType.RelativeDeviation,
                bmr=0.1,
            ),
        )
        result = model.execute()
        assert result.has_completed
        gof = result.gof
        doses = np.asarray(cidataset.individual_doses)
        responses = np.log(cidataset.responses)
        groups = [responses[doses == dose] for dose in gof.dose]
        observed_log_means = np.array([group.mean() for group in groups])
        observed_log_sds = np.array([group.std(ddof=1) for group in groups])
        fitted_median = model.dr_curve(gof.dose, result.parameters.values)
        fitted_log_variance = np.exp(result.parameters.values[-1])

        assert gof.calc_mean == pytest.approx(np.exp(observed_log_means))
        assert gof.calc_sd == pytest.approx(np.exp(observed_log_sds))
        assert gof.residual == pytest.approx(
            (observed_log_means - np.log(fitted_median)) / np.sqrt(fitted_log_variance / gof.size)
        )

    @pytest.mark.mpl_image_compare
    def test_continuous_individual_plot(self, cidataset):
        model = continuous.Power(dataset=cidataset)
        model.execute()
        return model.plot()
