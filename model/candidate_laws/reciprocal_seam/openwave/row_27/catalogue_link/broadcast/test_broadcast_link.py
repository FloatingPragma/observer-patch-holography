"""Controls for the local order, missing faces and two tapped pilot channels."""

import json
from math import cos, sin, sqrt
from shutil import which

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.broadcast import (
    read as r,
)


def test_committed_comparison():
    assert r.m.matches(r.HERE / "readings.json", r.run())


def test_visibility_and_error():
    from sympy import symbols, factor

    t = symbols("t")
    assert factor((1 - t / 36) * 9 * (t + 4) ** 2 / 125 - t) == factor(
        (16 - t) * (t - 6) ** 2 / 500
    )
    for case in json.loads((r.HERE / "readings.json").read_bytes())["cases"]:
        a = case["limits"][0]
        gap = -a["visibility"] * sin(r.H) * case["normalized_change"]
        assert 2 * np.exp(-(2**55) * gap**2 / 16) < 5e-8
        for h in case["clocks"]:
            assert all(
                int(r.read_hand(h, n)["reference_intervals"]) == n for n in range(4)
            )
        for v in np.linspace(a["visibility"], case["limits"][1]["visibility"], 31)[
            1:-1
        ]:
            change = v * case["normalized_change"]
            x = v * (a["parked"] / a["visibility"])
            y = r.readout(
                x,
                x + change,
                float(r.Q(case["pilot_response"])) / 6,
                case["receivers"][0],
            )
            for k, z in y.items():
                assert abs(a["first"][k]) < abs(z) < abs(case["limits"][1]["first"][k])


def test_work_free_reference_and_same_clock():
    for d, p, C, f, g, listeners, arms in r.panels():
        z = r.points(d, p, C, f, g, listeners, arms)
        # Either orientation gives the same cosine. In the unassisted
        # case both reference preparations always emit and their losses agree.
        a = float(r.Q(z["source_response"])) / 6
        phase = float(r.Q(z["pilot_response"])) / 6
        for v in [row["visibility"] for row in z["limits"]]:
            for sign in (-1, 1):
                w = v * cos(sign * a)
                assert not any(r.readout(w, w, phase, z["receivers"][0]).values())
            base = z["blank_arrival"]
            x, y = (
                v * (1 - p + p * cos(a)) for p in [base, base + z["arrival_increase"]]
            )
            bill = (x - y) / v / (1 - cos(a)) * float(r.Q(z["cost"]))
            assert abs(bill - z["work"]) < 2e-12
            mark = r.readout(x, y, phase, z["receivers"][0], mixer=0)
            assert mark["phase_change"] < 0 and mark["write_change"] == 0


def extend(p, C, merged):
    # Algebraic completions only. Give unknown neighbours separate face labels
    # or join them to one exterior face. Both allow nonzero field advance.
    outside = np.flatnonzero(np.array(p["right"]) < 0)
    ext = np.zeros((len(C), 1 if merged else len(outside)))
    ext[outside, 0 if merged else np.arange(len(outside))] = -1
    area = np.r_[
        np.array(p["corners"]) / 6, len(outside) if merged else np.ones(len(outside))
    ]
    return np.column_stack((C, ext)), area


def test_unknown_exterior_and_early_channel():
    for d, p, C, f, g, listeners, arms in r.panels():
        rec = r.points(d, p, C, f, g, listeners, arms)
        extended = []
        fourth = []
        for merged in (False, True):
            M, A = extend(p, C, merged)
            H = (M.T @ M) / A[:, None]
            for k, x in enumerate(rec["spectral"]["moments"]):
                assert abs(np.linalg.matrix_power(H, k)[g, g] - float(r.Q(x))) < 1e-12
            fourth.append(np.linalg.matrix_power(H, 4)[g, g])
            E = np.array(arms, dtype=float)
            B = np.zeros((len(E), len(A)))
            history = [E]
            for count in range(1, 4):
                B = B - E @ M / (3 * A)
                E = E + B @ M.T / 3
                history.append(E)
                if count == 2:
                    np.testing.assert_allclose(
                        B[:2, g],
                        [
                            float(r.Q(rec[n]))
                            for n in ("source_response", "pilot_response")
                        ],
                        atol=1e-14,
                    )
                    reverse = rec["passive"]["reverse"]
                    np.testing.assert_allclose(
                        B[[0, 2], f],
                        [
                            float(r.Q(reverse["source_response"])),
                            float(r.Q(rec["pilot_response"])),
                        ],
                        atol=1e-14,
                    )
                if count == 3:
                    extended.append(B[1])
            for obs in rec["receivers"]:

                def read(rows):
                    v = np.zeros(3)
                    for i, t in enumerate(p["taps"]):
                        if t[0] == obs["owner"]:
                            v[t[1]] = rows[i]
                        elif t[3] == obs["owner"]:
                            v[t[4]] = -rows[i]
                    return v

                np.testing.assert_allclose(
                    read(history[1][1]), list(map(float, map(r.Q, obs["direct"])))
                )

                def display(v):
                    return v @ np.exp(2j * np.pi * np.arange(3) / 3)

                base = np.array([read(s[1]) for s in history])
                first = display(base[1])
                unit = read(history[1][2]) / 3
                single = display(unit) / first
                expect = complex(
                    float(r.Q(obs["real"])),
                    sqrt(3) * float(r.Q(obs["imag_over_sqrt3"])),
                )
                assert abs(single - expect) < 1e-13
                # A common causal temporal filter of the two traces gives zero.
                # The meter-dependent change does not.
                v = rec["limits"][0]["first"]["write_change"]
                test = base.copy()
                test[3] += v * unit

                def cross(a, b):
                    return np.convolve(a[:, 0], b[:, 1]) - np.convolve(a[:, 1], b[:, 0])

                z = cross(base, test)
                np.testing.assert_allclose(z[:4], 0, atol=1e-15)
                assert abs(z[4]) > 1e-12
                other = np.column_stack(
                    [np.convolve(y, [1, 0.2, -0.7]) for y in base.T]
                )
                assert max(abs(cross(base, other))) < 1e-15
        assert abs(fourth[0] - fourth[1]) > 1e-4
        # The guard cannot be dropped for an arbitrary later signal.
        assert np.max(abs(extended[0][: C.shape[1]] - extended[1][: C.shape[1]])) > 1e-4


@pytest.mark.collider
def test_both_mixers_and_collider_taps():
    gate = pytest.importorskip(
        "science.gateway_clock.gateway", reason="Put Collider on PYTHONPATH"
    )
    if not which("node") or not r.m.LDC.is_dir():
        pytest.skip("Needs Node and the adjacent Collider")
    jobs = []
    for d, p, C, f, g, listeners, arms in r.panels():
        jobs.append(dict(**p, arms=arms))
        a = r.points(d, p, C, f, g, listeners, arms)
        phi = float(r.Q(a["source_response"])) / 6
        psi = float(r.Q(a["pilot_response"])) / 6
        for state in a["limits"]:
            x, w = gate.quadrature(32)
            noise = x * np.sqrt(-2 * np.log(state["visibility"]))
            for flip, mode in [(0, "first"), (1, "inverse")]:
                Js = []
                for s in (0, 1):
                    prob = a["blank_arrival"] + s * a["arrival_increase"]
                    hand = 0.0
                    j = 0.0
                    for source, weight in [
                        (0, 1 - prob),
                        (-phi, prob / 2),
                        (phi, prob / 2),
                    ]:

                        def exits(z, sign):
                            return gate.exits(z, 1, hand=flip * np.pi + sign * r.H)

                        red, _ = exits(source + noise, -1)
                        blue, _ = exits(source + noise, 1)
                        hand += weight * np.sum(red.conj() * blue, axis=1) @ w
                        for tag in (-1, 1):
                            y, dy = exits(source + noise + tag * psi, 1)
                            j += 1.5j * weight * tag * np.sum(y.conj() * dy, axis=1) @ w
                    expected = state["occupied" if s else "parked"]
                    assert abs(hand - complex(cos(r.H), sin(r.H) * expected)) < 1e-14
                    Js.append(j)
                assert abs(Js[1] - Js[0] - state[mode]["write_change"]) < 1e-14
    r.collider(jobs)


def test_finite_moment_envelopes():
    from sympy import Rational, diff, simplify, sqrt, symbols

    t = symbols("t", positive=True)
    f = sqrt(t / (1 - t / 36))
    poly = (t - 9) ** 3 + 243 * (t - 9) - 729
    assert simplify(diff(f, t, 4) / f - 432 * poly / (t**4 * (t - 36) ** 4)) == 0
    for d, p, C, _, g, *_ in r.panels():
        cert = r.bounds.certificate(p, C, g)
        _, m, s, k = map(Rational, cert["moments"])
        u, v = map(Rational, [cert["gauss_linear"], cert["gauss_constant"]])
        a, b = [(-u + sign * sqrt(u**2 - 4 * v)) / 2 for sign in (-1, 1)]
        c = Rational(cert["lobatto_node"])
        wc = (9 * m - s) / (c * (9 - c))
        w9 = (s - c * m) / (9 * (9 - c))
        gauss = [(a, (b - m) / (b - a)), (b, (m - a) / (b - a))]
        lobatto = [(Rational(0), 1 - wc - w9), (c, wc), (Rational(9), w9)]
        for rule in (gauss, lobatto):
            for n, mu in enumerate((1, m, s, k)):
                assert simplify(sum(w * x**n for x, w in rule) - mu) == 0
        from sympy import exp

        for sign, z, rule in zip(
            (1, -1), cert["visibility_trillionths"], (gauss, lobatto), strict=True
        ):
            ideal = exp(-sum(w * f.subs(t, x) for x, w in rule) / 8)
            assert 0 < (sign * (10**12 * ideal - z)).evalf(25) < 1


def test_passive_probability_and_resolution():
    eps = 2.0**-42
    assert 0.715**4 * cos(2 * 0.013) > 0.25
    error = 2 * eps / (0.25 - eps)
    assert 2 * 24 * np.exp(-(2**90) * eps**2 / 2) < 1e-12
    for case in r.run()["cases"]:
        for flight in case["passive"].values():
            assert abs(flight["inferred_increase"] - case["arrival_increase"]) < 2e-8
            for row in flight["inputs"]:
                d1, d2, d3 = row["losses"]
                assert abs(d1 * d3 - (d2 - d1) ** 2) < 1e-17
                lo = 2 * (d1 - error) ** 2 / (4 * d1 - d2 + 5 * error)
                hi = 2 * (d1 + error) ** 2 / (4 * d1 - d2 - 5 * error)
                assert 0 < lo < row["inferred"] < hi < 1
                assert hi - lo < 0.000085


def test_two_losses_alone_can_hide_a_second_amplitude():
    # Half idle, one quarter at each of two nontrivial cosines. The first
    # two losses are exactly those of a single magnitude with another rate.
    q = r.Q
    x, y = q(1, 2), q(3, 4)
    d1, d2, d3 = [
        sum((1 - f(c)) / 4 for c in (x, y))
        for f in (lambda z: z, lambda z: 2 * z**2 - 1, lambda z: 4 * z**3 - 3 * z)
    ]
    p, third = r.passive.infer(d1, d2)
    c = 1 - d1 / p
    assert 0 < p < q(1, 2)
    assert p * (1 - c) == d1 and p * (2 - 2 * c**2) == d2
    assert p * (1 - 4 * c**3 + 3 * c) == third < d3
