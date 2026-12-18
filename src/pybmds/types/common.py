from typing import Annotated, Any, Self

import numpy as np
from pydantic import BaseModel, ConfigDict, Field, GetCoreSchemaHandler, model_validator
from pydantic_core import CoreSchema, core_schema

from .. import bmdscore
from ..constants import BMDS_BLANK_VALUE, PriorClass
from .priors import ModelPriors


class LoudModelSettings(BaseModel):
    samples: Annotated[int, Field(ge=1_000, le=100_000)] | None = None
    burnin: Annotated[int, Field(ge=100, le=20_000)] | None = None
    n_chains: Annotated[int, Field(ge=1, le=4)] = 1
    priors: PriorClass | ModelPriors | None = None

    model_config = ConfigDict(extra="forbid", revalidate_instances="always")

    @model_validator(mode="after")
    def validate_loud_mcmc_settings(self) -> Self:
        prior_class = (
            self.priors.prior_class if isinstance(self.priors, ModelPriors) else self.priors
        )
        if prior_class is None:
            return self  # The model will resolve its default prior class.
        if prior_class is not PriorClass.bayesian_loud:
            if self.samples is not None or self.burnin is not None:
                raise ValueError("samples and burnin can only be set for Bayesian LOUD models.")
            return self

        samples = 50_000 if self.samples is None else self.samples
        burnin = 5_000 if self.burnin is None else self.burnin
        if samples * self.n_chains > 100_000:
            raise ValueError("LOUD total samples across all chains cannot exceed 100000.")
        if 5 * burnin > samples:
            raise ValueError("LOUD burnin cannot exceed 20% of samples per chain.")
        self.samples = samples
        self.burnin = burnin
        return self


def residual_of_interest(bmd: float, doses: list[float], residuals: list[float]) -> float:
    if bmd <= 0 or not residuals or not doses:
        return BMDS_BLANK_VALUE
    diffs = [abs(bmd - dose) for dose in doses[: len(residuals)]]
    index = diffs.index(min(diffs))
    return residuals[index]


def clean_array(arr: np.ndarray) -> np.ndarray:
    return np.nan_to_num(
        arr, nan=BMDS_BLANK_VALUE, posinf=BMDS_BLANK_VALUE, neginf=BMDS_BLANK_VALUE
    )


def loud_loglikelihood(value: float) -> float:
    """Convert the native LOUD negative log-likelihood for reporting."""
    if value == BMDS_BLANK_VALUE or not np.isfinite(value):
        return BMDS_BLANK_VALUE
    return -value


def valid_bmdscore_draw_mask(arr: np.ndarray) -> np.ndarray:
    arr = np.asarray(arr, dtype=float)
    return np.isfinite(arr) & (arr != BMDS_BLANK_VALUE)


def valid_bmdscore_draws(arr: np.ndarray) -> np.ndarray:
    arr = np.asarray(arr, dtype=float)
    return arr[valid_bmdscore_draw_mask(arr)]


def valid_bmdscore_draw_rows(arr: np.ndarray) -> np.ndarray:
    arr = np.asarray(arr, dtype=float)
    return np.isfinite(arr).all(axis=-1) & (arr != BMDS_BLANK_VALUE).all(axis=-1)


class PydanticNumpyArray(np.ndarray):
    # pydantic friendly numpy arrays

    @classmethod
    def __get_pydantic_core_schema__(
        cls, source_type: Any, handler: GetCoreSchemaHandler
    ) -> CoreSchema:
        return core_schema.no_info_after_validator_function(
            cls.validate,
            handler("list"),
            serialization=core_schema.plain_serializer_function_ser_schema(lambda x: x.tolist()),
        )


class NumpyIntArray(PydanticNumpyArray):
    @classmethod
    def validate(cls, v):
        try:
            return np.asarray(v, dtype="int")
        except TypeError as err:
            raise ValueError("invalid np.ndarray format") from err


class NumpyFloatArray(PydanticNumpyArray):
    # Numpy arrays, agumented
    @classmethod
    def validate(cls, v):
        try:
            return np.asarray(v, dtype="float")
        except TypeError as err:
            raise ValueError("invalid np.ndarray format") from err


def inspect_cpp_obj(obj: Any) -> str:
    """Prints struct contents using C++ function

    Captures stream from C++ function and stores in list of strings.

    Args:
        obj (Any): the object to inspect
    """
    return bmdscore.print(obj, False)


BOUND_FOOTNOTE = """
Standard errors estimates are not generated for parameters estimated on corresponding bounds,
although sampling error is present for all parameters, as a rule. Standard error estimates may not
be reliable as a basis for confidence intervals or tests when one or more parameters are on bounds.
"""


CONTINUOUS_TEST_FOOTNOTES = """\
Test 1: Test the null hypothesis that responses and variances don't differ among dose levels
(A2 vs R).  If this test fails to reject the null hypothesis (p-value > 0.05), there may not be
a dose-response.

Test 2: Test the null hypothesis that variances are homogenous (A1 vs A2).  If this test fails to
reject the null hypothesis (p-value > 0.05), the simpler constant variance model may be appropriate.

Test 3: Test the null hypothesis that the variances are adequately modeled (A3 vs A2). If this test
fails to reject the null hypothesis (p-value > 0.05), it may be inferred that the variances have
been modeled appropriately.

Test 4: Test the null hypothesis that the model for the mean fits the data (Fitted vs A3). If this
test fails to reject the null hypothesis (p-value > 0.1), the user has support for use of the
selected model.
"""
