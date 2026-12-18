import numpy as np
import pytest
from pydantic import BaseModel, ValidationError

from pybmds.constants import BMDS_BLANK_VALUE
from pybmds.types.common import (
    NumpyFloatArray,
    NumpyIntArray,
    loud_loglikelihood,
    residual_of_interest,
)


@pytest.mark.parametrize("nll", [BMDS_BLANK_VALUE, np.nan, np.inf, -np.inf])
def test_loud_loglikelihood_preserves_missing_values(nll):
    assert loud_loglikelihood(nll) == BMDS_BLANK_VALUE


def test_residual_of_interest():
    # failure case
    assert residual_of_interest(bmd=-9999, doses=[1, 2, 3], residuals=[0.1, 0.2, 0.3]) == -9999

    # above value
    assert residual_of_interest(bmd=2.1, doses=[1, 2, 3], residuals=[0.1, 0.2, 0.3]) == 0.2

    # below value
    assert residual_of_interest(bmd=1.9, doses=[1, 2, 3], residuals=[0.1, 0.2, 0.3]) == 0.2

    # exactly between value; chooses smaller value
    assert residual_of_interest(bmd=1, doses=[0, 2, 4], residuals=[0.1, 0.2, 0.3]) == 0.1


class ExampleModel(BaseModel):
    d: NumpyFloatArray


class ExampleIntModel(BaseModel):
    d: NumpyIntArray


class TestNumpyFloatArray:
    def test_successes(self):
        for data in [[1], [1, 2, 3], [[1, 2], [3, 4]]]:
            model = ExampleModel(d=data)
            assert np.allclose(model.d, data)
            assert model.d.dtype == float
            assert isinstance(model.d, np.ndarray)

    def test_failures(self):
        for data in ["a", ["a", "a"], None]:
            with pytest.raises(ValidationError):
                ExampleModel(d=data)

    def test_type_errors_are_reported_as_validation_errors(self):
        with pytest.raises(ValidationError, match="invalid np.ndarray format"):
            ExampleModel(d=[object()])
        with pytest.raises(ValidationError, match="invalid np.ndarray format"):
            ExampleIntModel(d=[object()])
