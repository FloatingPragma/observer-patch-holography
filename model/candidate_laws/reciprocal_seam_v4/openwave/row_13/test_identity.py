"""Direct calibrated comparisons and exact bounds on arbitrary minority amplitudes."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ...runner import check
from . import identity as i

RECEIPT = json.loads(Path(i.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(i.read(), RECEIPT)


def effect(raw):
    """Twice the probability matrix, scaled by the denominator."""
    h = sp.diag(*[2 * k for k in raw[:6]])
    for k, (a, b) in enumerate(combinations(range(6), 2)):
        total = raw[a] + raw[b]
        h[a, b] = 2 * raw[6 + 2 * k] - total + sp.I * (total - 2 * raw[7 + 2 * k])
        h[b, a] = sp.conjugate(h[a, b])
    return h


def test_success():
    n = sp.eye(3).col_join(sp.zeros(3))
    p = sp.zeros(3).col_join(sp.eye(3))
    thresholds = dict(
        classical=516900000, real=504600000, imaginary=504400000, pair=501500000
    )
    for mode, data in RECEIPT["readers"].items():
        for count, raw in zip(RECEIPT["counts"], data["guess_first"], strict=True):
            if not data["first"] <= count <= 64:
                continue
            a = effect(raw)
            for sign in (1, -1):
                if mode in ("real", "imaginary"):
                    basis = n + (sign if mode == "real" else sign * sp.I) * p
                else:
                    basis = n if sign == 1 else p
                h = a if sign == 1 else 2 * i.PREC * sp.eye(6) - a
                margin = basis.H * (h - 2 * thresholds[mode] * sp.eye(6)) * basis
                margin = margin.applyfunc(sp.expand)
                for size in (1, 2, 3):
                    assert margin[:size, :size].det(method="domain-ge") > 0


def test_pair_and_flags():
    parent = json.loads(Path(i.reader.__file__).with_suffix(".json").read_bytes())
    data = RECEIPT["readers"]["pair"]
    probabilities = np.array(parent["frequencies_times_1e10"]) / 1e10
    answer = (1 + np.array(data["weights"]) / i.UNIT) @ probabilities / 2
    np.testing.assert_allclose(
        answer, np.array(data["guess_first"][2]) / i.PREC, atol=4e-9, rtol=0
    )
    for d in RECEIPT["controls"].values():
        for t in (12, 20, 52, 64):
            a, b = d["N"][t // 4 - 1], d["P"][t // 4 - 1]
            assert max(a[0], b[0]) < min(a[1], b[1])


def test_independent_record_and_marked_copy():
    # Ignore all colour choices and reconstruct an independent arbitrary input
    # directly from trial probabilities, without assembling per-address forms.
    _, w, v, _, floor, det, _ = next(i.e.stops(False, "release", (20,)))
    sites = set(range(12))
    keys = [
        (*a, *b)
        for a in combinations(sorted(sites), 2)
        for b in combinations(sorted(sites - set(a)), 2)
    ]
    address = {x: k for k, x in enumerate(keys)}
    ix = np.fromiter(
        (
            address[tuple(np.flatnonzero(row == 5)) + tuple(np.flatnonzero(row == 4))]
            for row in w
        ),
        int,
    )
    x = np.array([1 + 1j, -2, 1 - 1j]) / np.sqrt(8)
    for mode, data in RECEIPT["readers"].items():
        weights = np.array(data["weights"])
        dec = (1 + weights[ix // 45 if mode == "pair" else ix] / i.UNIT) / 2
        matrix = np.array(effect(data["guess_first"][4]), complex) / (2 * i.PREC)
        marked = []
        for z in i.bases("classical" if mode == "pair" else mode):
            psi = z @ x
            u = v @ psi
            p = (abs(u) ** 2).sum(1)
            assert abs(p @ dec - np.vdot(psi, matrix @ psi)) < 1e-8
            if mode in ("real", "imaginary"):
                # Retain orthogonal class labels, trace them out at detection.
                records = sum(
                    (abs(v[:, :, j : j + 3] @ psi[j : j + 3]) ** 2).sum(1)
                    for j in (0, 3)
                )
                marked.append(records)
                assert abs((p - records) @ dec) > 0.004
            # Read the alternating-colour pass/fail flag jointly. Sum both outcomes.
            yes = np.zeros_like(p)
            yes[floor] = abs(u[floor] @ det) ** 2
            no = p.copy()
            no[floor] = (abs(u[floor] - np.outer(u[floor] @ det, det)) ** 2).sum(1)
            np.testing.assert_allclose((yes + no) @ dec, p @ dec, atol=2e-14, rtol=0)
        if mode in ("real", "imaginary"):
            np.testing.assert_array_equal(marked[0], marked[1])
            assert abs(marked[0] @ dec + marked[1] @ (1 - dec) - 1) < 1e-13
