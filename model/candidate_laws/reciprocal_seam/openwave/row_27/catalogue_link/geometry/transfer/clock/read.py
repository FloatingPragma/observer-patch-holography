"""Compare two running order hands on the transfer arms, with all exits kept."""

import argparse
from cmath import phase
from fractions import Fraction as Q
import json
from itertools import combinations, product
from pathlib import Path

import numpy as np
from sympy import Matrix, eye, ones, zeros

from .. import read as prior

src = prior.src
HERE = Path(__file__).resolve().parent
PATHS = ((644, 688, 691, 689), (664, 996, 1016, 968))
DETOUR = (644, 688, 664, 667, 666, 689)
COUNTS = range(8)
SCALE = 10**9


def path(edges, sites):
    out = zeros(len(edges), 1)
    for a, b in zip(sites, sites[1:]):
        out[edges.index(tuple(sorted((a, b))))] = 1 if a < b else -1
    return out


def repeated_mark(st, rim, edges, C):
    # No launch decision needs to read the order of either split hand.
    safe = [i for i, x in enumerate(rim) if x not in {644, 689, 664, 968}]
    i, j = next(
        (i, j)
        for i, j in combinations(safe, 2)
        if abs(src.lead.m.t.swap_term(st[rim[i]], st[rim[j]]).flux) in (1, 4)
    )
    cycle = prior.transposition(rim[i : j + 1]) + prior.transposition(
        rim[j:] + rim[: i + 1]
    )
    w = prior.execute(st, edges, cycle)[2]
    k = w[edges.index((665, 998))]
    assert w == k * C[:, 1] and abs(k) in (1, 4)
    positive = cycle[:: 1 if k > 0 else -1] * (4 // int(abs(k)))
    for a, b in product((0, 1), repeat=2):
        term = st.copy()
        for enabled, sites in zip((a, b), PATHS, strict=True):
            if enabled:
                u, v = sites[0], sites[-1]
                term[u], term[v] = term[v], term[u]
        check, labels, impulse = prior.execute(term, edges, positive)
        assert check == term and all(i == j for i, j in labels.items())
        assert impulse == 4 * C[:, 1]


def prepare():
    _, start, edges, faces, D, C = src.fixture()
    static, rows = src.static(start, edges, D)
    charge = {}
    g = (
        D.T
        * (D * D.T + ones(13)).inv()
        * Matrix([src.lead.m.t.Q[start[i]] for i in sorted(start)])
    )
    v = Matrix.hstack(*(path(edges, p) for p in PATHS))
    assert not set(PATHS[0]) & set(PATHS[1]) and v.T * v == 3 * eye(2)
    alt = path(edges, DETOUR)
    assert D * (alt - v[:, 0]) == zeros(13, 1)
    # Each sector is identified by local charge records. No pulse label enters.
    sector = []
    for w, field in rows + [(Q(13, 40), g), (-Q(13, 40), g)]:
        charge.update(zip(sorted(start), map(int, D * field), strict=True))
        st = {i: {1: 1, 0: 0, -3: 5}[x] for i, x in charge.items()}
        st[968] = 4
        repeated_mark(st, faces[1], edges, C)
        gaps = []
        for sites in (*PATHS, DETOUR):
            a, b = sites[0], sites[-1]
            q = charge[b] - charge[a]
            assert q in (-1, 3)
            _, labels, impulse = prior.execute(st, edges, prior.transposition(sites))
            assert all(labels[x] == {a: b, b: a}.get(x, x) for x in labels)
            assert impulse == q * path(edges, sites)
            gaps.append(q)
        assert gaps[0] == gaps[2]
        if field == g:
            assert w in (-Q(13, 40), Q(13, 40))
        assert (alt - v[:, 0]).dot(field) == 0 and not alt.dot(v[:, 1])
        sector.append((Q(w), field, gaps[:2], field == g))
    # Local overlap and path norm are checked on every sector.
    for index, sites in enumerate((*PATHS, DETOUR)):
        u = path(edges, sites)
        a, b = (sorted(start).index(k) for k in (sites[0], sites[-1]))
        mixed = ((D[b, :] - D[a, :]) * static * u)[0]
        assert mixed == (0 if index == 1 else -Q(3, 14))
        assert sum(w * gaps[index % 2] ** 2 for w, _, gaps, _ in sector) == 0
    # Aggregate repeated placements before reading any phase. The sign
    # separates A and B, the full Gauss reading fixes the gradient.
    labels = {}
    for w, field, gaps, pulse in sector:
        key = (w > 0, tuple(field))
        if key in labels:
            weight, _, prev, is_pulse = labels[key]
            assert prev == gaps and is_pulse == pulse
            w += weight
        labels[key] = (w, field, gaps, pulse)
    return C, v, list(labels.values())


def calibration(C):
    """Covariance of E and B around one sharp preparation, in actual units."""
    c = np.asarray(C, float)
    k, U = np.linalg.eigh(c.T @ c)
    f = np.sqrt(k / (1 - k / 36))
    e = 9 * ((c @ U) * (f / k)) @ (c @ U).T
    t = 9 * (U * (f * (1 - k / 36))) @ U.T
    return np.block([[e, e @ c / 6], [c.T @ e / 6, t + c.T @ e @ c / 36]])


def kernels(C, v):
    T = (eye(15) - C * C.T / 9).row_join(C / 3).col_join((-C.T / 3).row_join(eye(3)))
    row = v.T.row_join(zeros(2, 3))
    total = zeros(2, 18)
    cov = calibration(C)
    for n in COUNTS:
        field = total[:, :15]
        assert field * v == (field * v).T
        u = np.asarray(total, float)
        yield n, total, field * v, field * (4 * C[:, 1]), np.diag(u @ cov @ u.T)
        total += row
        row *= T


def visibility(rows, k, q):
    # Signed pulses occur only within the unrearranged charge sector.
    duty = Q(src.LIVE[k]) / Q(13, 40)
    return (
        1
        - float(duty)
        + sum(float(w / Q(13, 40)) * np.cos(float(q * value) / 54) for w, value in rows)
    )


def predictions(C, v, sectors):
    waves = {k: src.pulse(C, k)[2] for k in (4, 7)}
    earlier = []
    for n, total, response, pilot, variance in kernels(C, v):
        pools = {k: [0j, 0j] for k in (4, 7)}
        total_angle = [Q(0), Q(0)]
        counted = np.zeros((2, 2))
        earlier.append(pilot)
        second = earlier[n - 3] if n >= 3 else zeros(2, 1)
        floor = 1
        for w, field, gaps, pulse in sectors:
            k = 4 if w > 0 else 7
            for i, q in enumerate(gaps):
                # Other hand is split at launch, then unread.
                angle = (
                    -Q(
                        2 * n * q * v[:, i].dot(field)
                        + q * q * response[i, i]
                        + q * gaps[1 - i] * response[i, 1 - i]
                    )
                    / 108
                )
                visibility0 = np.exp(-q * q * variance[i] / (2 * 54**2))
                visibility0 *= np.cos(float(q * gaps[1 - i] * response[i, 1 - i]) / 108)
                if pulse:
                    visibility0 *= visibility(
                        [(a, total[i, :].dot(b)) for a, b in waves[k]], k, q
                    )
                floor = min(floor, visibility0)
                assert abs(angle) < 3
                assert visibility0 > 0.70
                pools[k][i] += float(abs(w)) * visibility0 * np.exp(1j * float(angle))
                total_angle[i] += w * angle
                # Signs are independent. Reconstruct the two individual
                # responses and the midpoint from the same four settings.
                phases = []
                for a, b in product((1, -1), repeat=2):
                    phi = angle - Q(q * (a * pilot[i] + b * second[i])) / 54
                    assert abs(phi) < 3
                    parity = bank(visibility0 * np.exp(1j * float(phi)))
                    phases.append(phase(decode(parity)))
                centre, x, y = (
                    np.array([[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1]])
                    @ phases
                    / 4
                )
                assert abs(-54 * x / q - float(pilot[i])) < 2e-7
                assert abs(-54 * y / q - float(second[i])) < 2e-7
                counted[0 if k == 4 else 1, i] += float(abs(w)) * centre
        assert total_angle == [Q(n, 252), 0]
        assert (
            np.max(abs(counted[0] - counted[1] - np.array(total_angle, float))) < 6e-9
        )
        yield n, pools, total_angle, pilot, second, floor, counted


def bank(z):
    return [round(SCALE * (1 + float(x)) / 2) for x in (z.real, z.imag)]


def decode(pair):
    return complex(*(2 * v / SCALE - 1 for v in pair))


def run():
    old = json.loads((prior.HERE / "readings.json").read_text())
    assert old == prior.run()
    C, v, sectors = prepare()
    result = []
    # Independent calibration using full writes on fresh copies, one per hand.
    response = [x[2] for x in kernels(C, v)]
    d = [response[n + 1] - response[n] for n in range(3)]
    R = (91 * d[0] - 144 * d[1] + 81 * d[2]) / 28
    assert R == v.T * (eye(15) - C * (C.T * C).inv() * C.T) * v
    # Predict every later self and mutual correction from those three taps.
    weights = {4: (9 * d[1] - 2 * d[0] - 7 * R) / 3}
    weights[7] = d[0] - R - weights[4]
    intervals = [R.copy() for _ in COUNTS]
    for k, coeff in weights.items():
        a, b = 1, 1 - Q(k, 9)
        for j in COUNTS:
            intervals[j] += coeff * a
            a, b = b, (2 - Q(k, 9)) * b - a
    recovered = [sum(intervals[:n], zeros(2)) for n in COUNTS]
    assert recovered == response
    response = recovered
    rates = [
        [
            sum(
                -abs(w) * (2 * q[i] * v[:, i].dot(field) + q[i] ** 2 * R[i, i]) / 108
                for w, field, q, _ in sectors
                if (w > 0) == arm
            )
            for i in range(2)
        ]
        for arm in (True, False)
    ]
    assert rates == [[Q(101, 120960), -Q(83, 20160)], [-Q(379, 120960), -Q(83, 20160)]]
    assert sum(w * q[0] ** 2 for w, _, q, _ in sectors if w > 0) == Q(19, 10)
    # Leave the mode deliveries untouched and replace the charge switches
    # of A by those of B. Every terminal gradient now has the same frequency.
    control = [(w, f, q, b) for w, f, q, b in sectors if b or w < 0]
    control += [(-w, f, q, b) for w, f, q, b in sectors if not b and w < 0]
    assert all(
        sum(w * q[i] * (v[:, i].dot(f)) for w, f, q, b in control) == 0 for i in (0, 1)
    )
    assert all(
        sum(w * (f.dot(f)) for w, f, q, b in arm) == 0 for arm in (control, sectors)
    )
    for n, pools, angles, pilot, second, floor, counted in predictions(C, v, sectors):
        banks = {str(k): [bank(z) for z in zs] for k, zs in pools.items()}
        diff = [
            phase(decode(a) / decode(b))
            for a, b in zip(banks["4"], banks["7"], strict=True)
        ]
        for arm, sign in enumerate((True, False)):
            for i in (0, 1):
                correction = sum(
                    abs(w)
                    * (
                        q[i] ** 2 * (response[n][i, i] - n * R[i, i])
                        + q[0] * q[1] * response[n][0, 1]
                    )
                    / 108
                    for w, _, q, _ in sectors
                    if (w > 0) == sign
                )
                assert (
                    abs(counted[arm, i] + float(correction - n * rates[arm][i])) < 3e-9
                )
        result.append(
            dict(
                count=n,
                arm_A=banks["4"],
                arm_B=banks["7"],
                pooled_A_minus_B=[round(x, 10) for x in diff],
                mean_phase_A_minus_B=list(map(str, angles)),
                signed_pilot_integrals=[list(map(str, x)) for x in (pilot, second)],
                from_marked_banks=counted.round(10).tolist(),
                min_sector_visibility=round(floor, 7),
            )
        )
    return {
        **{
            k: old[k]
            for k in ("release", "run", "manifest_sha256", "lead", "lead_sha256")
        },
        "paths": [list(x) for x in PATHS],
        "charge_sectors_including_both_arms": len(sectors),
        "distinct_charge_readings": len(set(tuple(g) for _, g, _, _ in sectors)),
        "matched_gradient_control_difference": [0, 0],
        "positive_X_Y_denominator": SCALE,
        "calibration_response": [
            [[str(a) for a in row] for row in x.tolist()] for x in d
        ],
        "longitudinal": [[str(a) for a in row] for row in R.tolist()],
        "calibrated_rates_A_then_B": [list(map(str, r)) for r in rates],
        "banks": result,
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    arg = parser.parse_args()
    data = run()
    if arg.verify:
        assert data == json.loads((HERE / "readings.json").read_text())
        print("Verified both matter clocks.")
    else:
        print(json.dumps(data, indent=2))
