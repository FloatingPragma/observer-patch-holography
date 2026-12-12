"""Independent checks of the detector, coverage and support."""

from decimal import Decimal, localcontext
from math import comb
import json
import numpy as np
from scipy.linalg import cosm, sinm
from sympy import Matrix
from . import measure as m
import pytest

R = json.loads(m.FILE.read_bytes())
U = R["unit"]


@pytest.mark.xfail(strict=False, reason="the residual is rounded to integer units; another BLAS moves it by two units")
def test_replay():
    assert m.run() == R


def test_filter_commands_and_axes():
    t, c, A, *_ = m.src.chart(1, False)
    f = m.clock.local.Field(c.toarray(), A, t.seams, 1)
    _, _, V = np.linalg.svd(f.field, full_matrices=False)
    V = V[::-1]
    for k in range(18):
        step = (V * np.exp(1j * 2**k * np.angle(f.phase))) @ V.T
        assert np.max(abs(step - np.diag(np.diag(step)))) < 1e-10
    x = np.diag(np.sqrt(np.arange(1, 20)), 1)
    x = (x + x.T) / 8
    for k, op in enumerate((sinm, cosm)):
        a = (8 << k) * np.exp(1 / 128)
        b = np.exp(1 / 32)
        y = (a * op(x) - b * op(2 * x) - 15 * k * np.eye(20))[:, 0] / (a + b + 15 * k)
        assert abs(y[0]) + abs(y[k + 3]) < 1e-14
        assert m.pp(y @ y) == R["herald"][k]
        assert m.pp(y[k + 1] ** 2 / (y @ y)) == R["weight"][k]
        np.testing.assert_allclose(
            y[:17] ** 2 / (y @ y), m.series(bool(k))[0], atol=1e-14, rtol=0
        )


def test_bank():
    with localcontext() as ctx:
        ctx.prec = 55
        for t in R["trials"]:
            for n, k, e in zip(t["flashes"], t["dark"], t["upper"], strict=True):
                for dx in (0, -1):
                    r = Decimal(e + dx) / U
                    tail = sum(
                        comb(n, j) * r**j * (1 - r) ** (n - j) for j in range(k + 1)
                    )
                    assert (tail < Decimal(1) / 5400) == (dx == 0)
        assert sum(sum(b["dark"]) for b in R["trials"]) == 37
        assert sum(sum(b["flashes"]) for b in R["trials"]) == 6709823661
        assert 0.89879 < R["retention"] / U < 0.89880
        assert R["phase_gain"][0] == 0 and min(R["reset_gain"][1:]) > U * 0.4999999


def test_cyclic():
    # Rebuild powers on seams, map back onto face cuts only at the end.
    t, c, area, *_ = m.src.chart(1, False)
    C = c.toarray().astype(int)
    inv = np.array([pow(int(round(x * 6)), -1, 331) * 6 for x in area])
    T = C @ np.diag(inv) @ C.T
    for r in R["records"]:
        v = np.zeros(105, dtype=int)
        for bit, contact, s in zip(
            r["move"], R["contacts"], (1, r["sign"]), strict=True
        ):
            v[t.seams.index(tuple(contact))] = int(bit) * 3 * s
        rows = []
        for _ in range(26):
            rows.append((v @ C)[:-1] % 331)
            v = T @ v % 331
        assert int(Matrix(rows).det(method="domain-ge")) % 331 == r["determinant"] != 0


def test_all_sectors():
    for r in R["records"]:
        x = np.asarray(r["power"]) / U
        total = sum(x)
        for j in range(27):
            # Independent total occupation formula through two.
            v = 0 if not j else x[j - 1]
            cum = (
                (1 + total + total**2 / 2)
                if not j
                else v
                + 1
                - 2 * v
                + v * total
                + total
                + v
                - 2 * v * total
                + v * total**2 / 2
            )
            assert abs(1 - np.exp(-total) * cum - r["omitted"][j] / U) < 1e-11
            zero = np.exp(-x)
            if j:
                zero[j - 1] *= v
            odds = 1 / zero - 1
            small = zero.prod() * (
                1 + sum(odds) + np.triu(np.outer(odds, odds), 1).sum()
            )
            assert abs(4 * small * (1 - small) - r["three"][j] / U) < 1e-9
        assert max(r["omitted"]) > 8e8 and min(r["three"]) > 1e7
        assert r["raw_factor"] > r["factor"]
        if r["move"] == "11":
            assert min(r["phase"]) > 2e8
            assert r["loss"] < 0.035 * U
        else:
            assert not any(r["phase"])
    assert sum(b["misses"] for b in R["blind"]) == 0
    assert sum(b["marked"] for b in R["blind"]) == 3415
    for b in R["blind"]:
        ref = R["records"][2 if b["sign"] == 1 else 5]["phase"][b["line"]]
        assert abs(b["prediction"] - ref) < 50
        assert sum(b["words"]) == 16384 and b["marked"] > 40
