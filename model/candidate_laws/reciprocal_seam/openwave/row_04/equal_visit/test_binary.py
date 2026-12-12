"""Number-basis tests of the click bound, including phase aliases and loss."""

from math import exp, factorial, sqrt
import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_04.equal_visit.binary import (
    HERE,
    PRECISION,
    ETA,
    POWERS,
    PHASES,
    ONE,
    leakage,
    single,
    single_upper,
    two,
    lower,
    upper,
    no_click,
    digest,
)


def series(v, t):
    # Number n contributes amplitude v[n]. The randomized receiver
    # sums amplitudes with equal residue before squaring them.
    powers = np.array([sqrt(t**n / factorial(n)) for n in range(len(v))])
    return exp(-t) * sum(abs(sum((v * powers)[i::PHASES])) ** 2 for i in range(PHASES))


def test_alias():
    assert leakage(ONE) < 0.001035
    for n in (0, 1, 2, 3, 4, 12):
        for sign in (-1, 1):
            v = np.zeros(36)
            v[n], v[n + 12] = 0.8, sign * 0.6
            for t in (*POWERS, ONE):
                diag = sum(a * a * t**j / factorial(j) for j, a in enumerate(v))
                assert abs(exp(t) * series(v, t) - diag) <= leakage(t) + 1e-14


def test_mixture():
    # Including vacuum, the most dangerous two-count case, and any
    # number outside the target packet. Trace out the second port.
    from math import comb

    for n in range(15):
        for outside in range(4):
            v = np.array(
                [
                    sqrt(comb(n, j) * ETA**j * (1 - ETA) ** (n + outside - j))
                    for j in range(n + 1)
                ]
            )
            target = float((n, outside) == (1, 0))

            # Diagonal after loss. No interference between different n.
            def dark(t):
                return exp(-t) * sum(
                    a * a * t**j / factorial(j) for j, a in enumerate(v)
                )

            p = np.array([dark(t) for t in POWERS])
            assert max(two(p, 0), lower(p, 0), single(dark(ONE), 0)) <= target + 1e-13
            assert min(upper(p, 0), single_upper(dark(ONE), 0)) >= target - 1e-13
    assert single(exp(-ONE) * (1 - ETA + ETA * ONE), 0) > 0.99
    assert single(exp(-ONE), 0) < 0


def test_number_calculation():
    # Equal-norm coherent histories with one component outside the reference.
    a = np.array([0.13 + 0.01j, 0.07])
    b = np.array([0.13 - 0.01j, -0.07])
    s = np.vdot(a, a).real
    L = np.vdot(a, b)
    powers = (*POWERS, ONE)
    direct = no_click(s, L, a[0], b[0], powers=powers)
    for i, t in enumerate(powers):
        total = 0.0
        for j in range(10):
            for k in range(10 - j):

                def arm(z):
                    env = (
                        z[0] ** j
                        * z[1] ** k
                        * sqrt((1 - ETA) ** (j + k) / factorial(j) / factorial(k))
                    )
                    return env * np.array(
                        [
                            (z[0] * sqrt(ETA)) ** n / sqrt(factorial(n))
                            for n in range(26)
                        ]
                    )

                total += series(arm(a) - arm(b), t)
        predicted = total / (2 * (exp(s) - np.exp(L).real))
        assert abs(direct[i] - predicted) < 1e-12


def test_bounds():
    r = json.loads((HERE / "binary.json").read_bytes())
    assert r["source_sha256"] == digest(HERE / "trials.json")
    assert r["design_sha256"] == digest(HERE / "BINARY_DESIGN.md")
    assert r["precision"] == PRECISION
    assert r["native"]["contacts"] == 290
    assert r["all"]["contacts"] == 8605
    for entry in [r["all"], r["native"], *r["levels"]]:
        assert abs(lower(entry["no_click"]) - entry["minimum"]) < 1e-9
        assert 0.957 < entry["minimum"] < 0.958
        assert entry["two_min_relaxed"] > 0.946
        assert entry["single_min"] > 0.951
        assert entry["marked_upper"] < 0.026
        assert entry["orthogonal_upper"] < 0.001
        assert entry["single_pass"] == entry["contacts"]
        for s in entry["stopped"]:
            if s["wait"] >= 13:
                assert s["upper"] < 0.83 and s["single_upper"] < 0.886
                assert s["below_94"] == s["single_below"] == entry["contacts"]
