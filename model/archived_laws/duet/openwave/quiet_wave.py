"""A finite contrast test of a stable source-free field on one cell."""

from fractions import Fraction
import json
from math import comb
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from .. import candidate as law
from . import quiet_decay, quiet_rank
from ..receipts import same

RECEIPT = Path(__file__).with_suffix(".json")


def mode_count():
    # L on the 20 dual vertices, integer polynomial vanishing exactly.
    _, k, cycles = law.graph()
    k = np.asarray(k, dtype=object)
    assert k.shape == (20, 30) and not (k @ cycles).any()
    a = k @ k.T
    eye = np.eye(len(a), dtype=object)
    assert not (
        a @ (a - 2 * eye) @ (a - 3 * eye) @ (a - 5 * eye) @ (a @ a - 6 * a + 4 * eye)
    ).any()
    return 1 + 2 * 5


def comparison(stride, degree, modes, upper, floor, loss):
    # Rounding the prefactor up to 11 also covers the smaller ground opening.
    iv = MPIntervalContext()
    iv.dps = 40
    for clock, key in (("question_factor", "questions"), ("tick_factor", "ticks")):
        assert loss["launch"]["five_T"][key]["prefactor"] < 11
        assert 11 * iv.mpf(str(loss[clock])) ** stride < iv.mpf(upper)
    order = comb(modes + degree - 1, degree)
    if degree == 2:
        # Each conjugate pair has the same product as the static pair 1*1.
        order -= (modes - 1) // 2
    first = Fraction("4.11e-10")
    late = Fraction(upper)
    error = (first - (2**order - 1) * late) / 2**order
    assert error > Fraction(floor)
    return dict(
        degree=degree,
        stride=stride,
        contrasts=order + 1,
        late_upper=upper,
        error_above=floor,
    )


def collect(rank, loss):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    # quiet_rank verifies a strict outward bound before midpoint conversion.
    third = rank["rows"][1]
    assert rank["homes"] == [0, 6, 15] and third["reading"] == "third"
    assert third["contrasts_1e12"][1] > 411
    modes = mode_count()
    return dict(
        modes_at_most=modes,
        launch="Y",
        detector="third ready at 15 after ignored questions or ready marks",
        initial_above="4.11e-10",
        cases=[
            comparison(600000, 1, modes, "5.2e-20", "2e-13", loss),
            comparison(1000000, 2, modes, "1.5e-33", "1.78e-28", loss),
        ],
    )


def verify(rank, loss):
    result = collect(rank, loss)
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Quiet wave comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(quiet_rank.verify(), quiet_decay.verify()), indent=2))
