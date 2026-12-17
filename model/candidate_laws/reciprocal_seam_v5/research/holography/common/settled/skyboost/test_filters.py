"""Ten independent admission rows and a separate signed record at the other end."""

import json
from fractions import Fraction as F
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np

from . import compare as c
from . import filters as f
from .interval import certificate, inverse

DATA = json.loads(Path(__file__).with_name("receipt.json").read_text())


def test_exact_both_surveys_and_position_control():
    for gentle in (False, True):
        a, b, g, h = (
            (F(5, 4), F(3, 4), F(9, 7), F(4, 7))
            if gentle
            else (F(5, 3), F(4, 3), F(3), F(2))
        )
        targets = [
            (1, 0, 0, 0),
            (a, b, 0, 0),
            (a, -b, 0, 0),
            (a, 0, b, 0),
            (a, 0, -b, 0),
            (a, 0, 0, b),
            (a, 0, 0, -b),
            (g, h, h, 0),
            (g, h, 0, h),
            (g, 0, h, h),
        ]
        assert [x.normal for x in f.survey(gentle)] == targets
        for op in f.survey(gentle):
            assert f.certify(op)
            n, *v = op.normal
            assert n**2 - sum(x * x for x in v) == 1 and n > 0
            assert (n * F(3, 4) < 1) == (gentle or n == 1)
        cols = list(combinations_with_replacement(range(4), 2))
        design = np.array(
            [[F(n[i]) * n[j] * (1 + (i != j)) for i, j in cols] for n in targets],
            dtype=object,
        )
        assert np.array_equal(inverse(design) @ design, np.eye(10))
        # A sharp entrance mark removes X and Y on an unknown signal.
        marked = [k for k, (i, j) in enumerate(cols) if i in (0, 3) and j in (0, 3)]
        assert np.linalg.matrix_rank(design[:, marked].astype(float)) == 3


def test_generator_and_replay():
    live = c.run()
    assert live["source"]["manifest"] == DATA["source"]["manifest"]
    assert live["source"]["extract"] == DATA["source"]["extract"]
    assert abs(sum(live["spare"]["misses"]) + live["spare"]["ready"] - 1) < 1e-13
    assert 0.9995 < live["spare"]["ready"] < 0.9996
    assert live["family_failure_bound"] < 4e-7
    for name, rows in DATA["banks"].items():
        for a, b in zip(rows, live["banks"][name], strict=True):
            assert (a["normal"], a["word"], a["paired"]) == (
                b["normal"],
                b["word"],
                b["paired"],
            )
            assert F(a["budget_fraction"]) * F(a["d"]) == F(1, 32)
            for record in (a, b):
                for axis in ("Z", "Y"):
                    z = record["held"][axis]
                    assert z["max_error"] < 0.0002
                    assert all(sum(y) == c.N for y in z["observed"])
                assert all(sum(y) == c.N for y in record["admissions"])
                assert sum(record["AC_DB_return"]) == c.N
                assert record["AC_DB_return"][-1] == 0
                assert record["AC_DB_return"][-2] > 1000


def test_confidence_and_controls():
    eps = DATA["epsilon"]
    n = DATA["N"]
    q = DATA["q"]
    assert eps == 1 / 2500 and q == 0.5
    for label, rows in DATA["banks"].items():
        enclosure = certificate(rows, n)
        assert enclosure == DATA["bounds"][label]
        assert enclosure["preconditioned_error_upper"] < 0.76
        if label == "gentle":
            assert max(enclosure["gamma_upper"]) < 4 / 3
        for row in rows:
            m, *s = [float(F(t) * F(row["d"])) for t in row["normal"]]
            for k, a in enumerate(row["admissions"]):
                theory = q * (0.5 if k < 2 else 1) * (m + (-1) ** k * s[k // 2])
                assert abs(a[-1] / n - theory) < eps
            gain = float(F(row["d"]))
            assert abs(row["AC_DB_return"][-2] / n - q * gain**2 / 16) < eps
            for axis in ("Z", "Y"):
                u = 0.75 * np.eye(3)["XYZ".index(axis)]
                check(row, row["held"][axis]["observed"], u)
            for flag, bank in row["controls"].items():
                u = np.array([0.0, 0.75, 0.0]) if flag == "swap" else np.zeros(3)
                check(row, bank, u, swap=flag == "swap")
                # Y plus at the held detector rejects each altered operation.
                ref = row["held"]["Y"]["observed"][1][-2]
                assert (ref - bank[1][-2]) / n > 0.05


def check(record, bank, vector, swap=False):
    gate = (
        record["a"] * np.eye(2) + np.einsum("i,ijk->jk", record["b"], c.sky.PAULI)
    ) / record["denominator"]
    if swap:
        gate = gate[::-1]
    rho = (np.eye(2) + np.einsum("i,ijk->jk", vector, c.sky.PAULI)) / 2
    m = c.Q * gate @ rho @ gate.conj().T
    for row, obs in zip(bank, c.sky.PAULI, strict=True):
        assert sum(row) == c.N
        for k, sign in enumerate((1, -1)):
            ideal = np.trace(m @ (np.eye(2) + sign * obs)).real / 2
            assert abs(row[k - 2] / c.N - ideal) < c.EPS


def test_held_lapse_and_different_gains():
    # The raw incidence contribution cancels the conditional lapse factor.
    for op in (*f.survey(False), *f.survey(True)):
        for u in ([0, 0, 0.75], [0, 0.75, 0], [0.2, -0.3, 0.4]):
            rho = (np.eye(2) + np.einsum("i,ijk->jk", u, c.sky.PAULI)) / 2
            gate, _ = c.native(op.code, 0)
            m = gate @ rho @ gate.conj().T
            h = np.trace(m).real
            z = np.array([np.trace(m @ a).real / h for a in c.sky.PAULI])
            c.close(h * np.sqrt(1 - z @ z), float(op.gain) * np.sqrt(1 - np.dot(u, u)))
