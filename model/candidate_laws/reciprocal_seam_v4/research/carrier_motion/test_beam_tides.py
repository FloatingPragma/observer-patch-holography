"""Independent calculation with permutation histories and complex Gaussian moments."""

import json
from functools import cache
from hashlib import sha256
from math import comb, factorial, pi

import numpy as np
import pytest
from flint import arb, arb_mat, ctx

from ...openwave.row_26 import outside_words as ow
from . import beam_tides as b

DOC = json.loads(b.RAW.read_bytes())
G = pi / 4


def preparations():
    with ctx.workprec(188):
        basis = ow.frame()
        triple = ow.instruments()[1]
        p = arb_mat([r[1:] for r in triple.tolist()]) * basis
        cof = [
            (-1) ** j * arb_mat([row[:j] + row[j + 1 :] for row in p.tolist()]).det()
            for j in range(4)
        ]
        vec = arb_mat([[x / sum(map(abs, cof))] for x in cof])
        if (ow.target() * basis * vec)[0, 0] < 0:
            vec = -vec
        assert all(x.contains(0) for x in ow.flatten(p * vec))
        assert (ow.target() * basis * vec)[0, 0] > arb(".00697")
        delta = basis * vec
        blank = [arb(1), arb(1) / 3, arb(1) / 3, arb(1) / 3, arb(1) / 9, arb(0)]

        def arm(key):
            z = {"selected": arb(1) / 18, "remaining": -arb(1) / 9}.get(key, 0)
            a = 1 if key.endswith("+") else -1 if key.endswith("-") else 0
            args = list(blank)
            args[4] -= 2 * z
            for j in range(5):
                args[j + 1] += delta[j, 0] * a / 16
            return args

        for k, u in enumerate(list(ow.history(8))[6:]):
            mat = {}
            for key in DOC["trials"][("HG", "VH")[k]]:
                args = arm(key)

                def term(j, l, t=args, state=u):
                    return complex(
                        sum(
                            a * x
                            for a, x in zip(
                                t, ow.trace_row(state, 3 - j, 3 - l), strict=True
                            )
                        )
                    )

                ix = 1 - k
                cross = 0j if key.startswith("read") else term(ix, ix + 1)
                mat[key] = (np.array([term(j, j).real for j in range(4)]), cross)
            yield mat


@cache
def series(mean, width):
    # Moments of d=(Y+1/2)/108. Imaginary means implement the
    # cross term by analytic continuation of the characteristic function.
    mu = (mean + 0.5) / 108
    var = width / 108**2
    n = 18
    moments = [1, mu]
    for j in range(1, 2 * n + 3):
        moments.append(mu * moments[-1] + j * var * moments[-2])

    def power(k, extra):
        return sum(
            comb(k, l) * G ** (2 * (k - l)) * moments[2 * l + extra]
            for l in range(k + 1)
        )

    def coefficient(k):
        return (-4) ** k / factorial(2 * k + 1)

    if mean.imag == 0:
        assert abs(coefficient(n) * (10 * power(n, 0) + power(n, 2))) < 1e-29
    result = np.zeros((3, 2), complex)
    for k in range(n):
        c = coefficient(k)
        y = power(k, 0)
        result[0] += c * y / (k + 1) * np.array([1, 1 / (2 * k + 3)])
        result[1] += c * power(k, 1) / (k + 1) * np.array([1, 1 / (2 * k + 3)])
        result[2] += c * y * np.array([1, 1 / (2 * k + 2)])
    return result


def response(p, c, mean, width, price, eta):
    x = series(mean, width)[0].real
    y = series(mean - price, width)[0].real
    mult = c * np.exp(1j / 108 - 1 / 324)
    centre = mean - price / 2
    series(centre, width)
    z = series(centre + 1j * eta, width)
    return G * G * (p[0] * x - p[1] * y) - 2 * G * (
        (mult * z[1]).real + (mult * z[2]).imag
    )


def chart():
    path = b.HERE / "phase_chart.json"
    assert sha256(path.read_bytes()).hexdigest() == DOC["chart"]
    raw = json.loads(path.read_bytes())["support"]
    names = DOC["holders"]
    edges = raw["field"]
    C = np.zeros((len(edges), len(raw["areas"])))
    for n, (*_, a, d) in enumerate(edges):
        C[n, a] = 1
        if d >= 0:
            C[n, d] = -1

    def row(link):
        i, j = [names[t] for t in link]
        return np.array(
            [int((i, j) == (a, d)) - int((j, i) == (a, d)) for a, _, d, *_ in edges]
        )

    B = np.array(
        [int(d in DOC["guards"]) - int(a in DOC["guards"]) for a, _, d, *_ in edges]
    )
    assert abs(B).sum() >= 5
    col = np.array(
        [
            B,
            B + row("VH"),
            B + row("VH") + row("HG"),
            B + row("VH") + row("HG") + row("GI"),
        ]
    )
    taps = np.stack([row(link) for link in b.TAPS])
    return C, np.array(raw["areas"], float), row, col, taps


def test_all_means():
    C, A, row, positions, taps = chart()
    assert sha256(ow.OUT.read_bytes()).hexdigest() == DOC["outside_words"]
    assert np.array_equal(abs(C[:, [1, 4, 6]]).sum(axis=0), [6, 10, 40])
    L = C.T @ C
    obs = np.vstack((taps, C[:, [1, 4, 6]].T))
    counts = 0
    for i, family in enumerate(preparations()):
        ix = 1 - i
        moving = ("HG", "VH")[i]
        m = row(moving)
        a = C.T @ m
        for key, rec in DOC["trials"][moving].items():
            replacement = A.copy()
            replacement[[1, 4, 6]] = [1.125, 1.5, 20]
            weights = [
                1
                / (
                    9
                    * (
                        replacement
                        if key == "geometry"
                        or (key, j) in [("transient", 1), ("late", 2)]
                        else A
                    )
                )
                for j in [0, 1, 2]
            ]
            r = weights[0]
            v = a - L @ (r * a)
            var = 9 * (v @ v + 9 * ((r * a) @ (r * a)))
            eta = a @ v / 6
            price = (a * r) @ a
            mu = -positions[ix] @ C @ (r * a)
            assert abs(eta) < 0.2 and var > 2
            p, c = family[key]
            start = p @ positions
            for launch, values in rec.items():
                for sign, tape in zip([-1, 1], values, strict=True):
                    impulse = 9 * sign * row(launch) @ C
                    if key.startswith("bias"):
                        impulse += 360 * taps[0] @ C
                    mean = mu + impulse @ (r * a)
                    Q, J = (
                        (0, 0)
                        if key in ["held", "geometry"]
                        else response(p[ix : ix + 2], c, mean, var, price, eta)
                    )
                    # Direct face recurrence using the integrated and
                    # terminal increments. No link iteration.
                    x1 = impulse - start @ C
                    x2 = x1 - L @ (r * x1) - start @ C - J * a
                    x3 = x2 - L @ (r * x1 + weights[1] * x2) - start @ C - Q * a
                    f1 = r * x1
                    f2 = f1 + weights[1] * x2
                    f3 = f2 + weights[2] * x3
                    predicted = np.stack(
                        [
                            obs @ (start + C @ f1),
                            obs @ (start + C @ f2 + Q * m),
                            obs @ (start + C @ f3 + Q * m),
                        ],
                        axis=1,
                    )
                    assert np.max(abs(predicted - tape)) < 1.5e-12, (
                        moving,
                        key,
                        launch,
                        np.max(abs(predicted - tape)),
                    )
                    counts += predicted.size
    assert counts == 10920


def test_time_dependent_controls():
    r = b.make()
    assert r == json.loads((b.HERE / "beam_tides.json").read_bytes())
    for stage in r["stages"].values():
        for key, rec in stage["records"].items():
            for j, (low, high) in enumerate(rec["sums_at_h_one_third"]):
                changed = key == "geometry" or (key, j) in [
                    ("transient", 1),
                    ("late", 2),
                ]
                assert low < (22.625 if changed else 19) < high and high - low < 1e-6
            if key == "transient":
                assert rec["early_W"][1] < -0.012
            else:
                assert rec["early_W"][0] <= 0 <= rec["early_W"][1]
    hidden = r["stages"]["VH"]["contrasts"]
    assert hidden["hidden+"]["W"]["observed"][1] < hidden["bias+"]["W"]["observed"][0]


def test_rank_and_controls():
    d = b.read(DOC["trials"]["VH"]["blank"])
    d[b.T] = d[b.W]
    with pytest.raises(ValueError):
        b.solve(d, 2)
    d = b.read(DOC["trials"]["VH"]["blank"])
    d[b.T][b.N][2] += b.ONE
    with pytest.raises(AssertionError):
        b.solve(d, 2)
