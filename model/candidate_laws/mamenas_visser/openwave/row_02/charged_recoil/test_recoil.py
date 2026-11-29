import copy
import gzip
import json
import math
from pathlib import Path

import numpy as np
import pytest

from . import headline
from . import structure_read
from .__main__ import FOURIER, R


FOLDER = Path(__file__).resolve().parent


def read(name):
    return json.loads(gzip.decompress((FOLDER / name).read_bytes()))


def test_opposite_recoil_is_measured_on_the_joint_wave():
    incident = (FOURIER[:, 0] + FOURIER[:, 1]) / math.sqrt(2)
    phase = np.ones((5, 5))
    np.fill_diagonal(phase, -1)
    final = (
        FOURIER.conj().T @ (phase * incident[:, None] / math.sqrt(5)) @ FOURIER.conj()
    )
    p = abs(final) ** 2
    for j in R:
        for q in R:
            assert (
                abs(
                    p[j, q]
                    - ((9 if q == 0 else 4) / 50 if (j + q) % 5 in (0, 1) else 0)
                )
                < 2e-15
            )


def test_signed_phase_and_density_have_different_symmetries():
    native = headline.images("native", 0, 2)
    assert native == headline.images("native", 1, 2)
    for j in R:
        assert (
            abs(
                headline.images("reference", 0, 2)[j]
                - headline.images("reference", 1, 2)[(-j) % 5]
            )
            < 1e-15
        )
    assert (
        abs(
            headline.images("reference", 0, 2)[1]
            - headline.images("reference", 1, 2)[1]
        )
        > 0.2
    )


def test_impossible_joint_momentum_rejected():
    d = read("counts.json.gz")
    bank = next(iter(d["panels"].values()))["readings"]["1/momentum"][0]
    bank[1] -= 1
    bank[3] += 1
    with pytest.raises(AssertionError):
        headline.analyze(d)


def test_false_direction_rejected_without_changing_the_launch_count():
    initial = read("counts.json.gz")
    d = read("structure.json.gz")
    bank = next(iter(d["sources"].values()))["1"][0]
    bank[1 + 5] += bank[1 + 1]
    bank[1 + 1] = 0
    with pytest.raises(AssertionError):
        structure_read.report(d, initial)


def test_conditional_native_record_conjugacy_on_the_actual_stocks():
    data = read("counts.json.gz")
    src = copy.deepcopy(next(iter(data["panels"].values())))
    stocks = headline.stocks_for(data, src)
    for a, b in ((0, 1), (2, 4)):
        np.testing.assert_allclose(
            headline.first_sign(stocks, a), headline.first_sign(stocks, b), atol=2e-15
        )
