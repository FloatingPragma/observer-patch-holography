import json
import numpy as np
import pytest

from .. import outside
from ..test_joint import doc
from . import check


def test_uniform_bound():
    args = [json.loads(p.read_bytes()) for p in check.SOURCES]
    assert check.compute(*args) == json.loads(
        (check.HERE / "guarantee.json").read_bytes()
    )
    args[1]["scale"] = 1 / 40
    with pytest.raises(AssertionError):
        check.compute(*args)


def test_independent_moment_errors():
    r = doc("array")
    raw = np.array(r["stay_products"])
    # Setting-dependent bias in each triangular matrix, with headroom for rounding.
    r["three_products"] = [raw + 99, raw - 99, raw + 94]
    r["p1"] += 1e-9
    for n, pairs in r["signs"].items():
        r["signs"][n] = np.array(pairs) - np.sign(pairs) * 99
    d = outside.assess(r, doc("readings"), doc("comparison"))
    for n, lo in doc("outside")["lower"].items():
        assert d["lower"][n] > lo - 1e-5
    r["three_products"][2][0] += 10**10
    with pytest.raises(ValueError):
        outside.assess(r, doc("readings"), doc("comparison"))


def test_two_appointments_and_drift_control():
    f, _ = outside.preparation.complete()
    alpha = 3 * f.write[:, f.edges.index((1, 3))]
    unit = f.phase
    # Opening, every measured wait, and late recurrences of individual lines.
    ages = [0, *outside.WAITS, *np.rint(2000 * np.pi / (-np.angle(unit))).astype(int)]
    for n in ages:
        a, b = [(unit**t - 1) * alpha for t in (n, n + 1)]
        np.testing.assert_allclose(
            np.linalg.norm(a - b), np.linalg.norm((unit - 1) * alpha), atol=1e-11
        )
        z = max(np.linalg.norm(a) ** 2, np.linalg.norm(b) ** 2)
        assert z * np.exp(-z) / 4 > 0.00061
    # A frozen field at the instant of opening makes both correlations zero.
    r = doc("array")
    for n, p in r["signs"].items():
        r["signs"][n] = np.zeros_like(p)
    assert (
        max(outside.assess(r, doc("readings"), doc("comparison"))["lower"].values())
        <= 0
    )
