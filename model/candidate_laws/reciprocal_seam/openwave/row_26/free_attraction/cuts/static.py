"""Exact exterior scalar transfer and optical pulse response on the cut chart."""

import argparse
from fractions import Fraction
from itertools import product
import json
from math import lcm

import networkx as nx
import numpy as np
import sympy as sp

from .....electric import CHARGE_THIRDS, repair_terms
from ....receipts import matches
from .common import HERE, X, LEAVES, inputs, Wiring

SLOTS = ("Y", "B", "C")


def sources(k, matched=False):
    # Retain both signs of the weak branch. Condition on the first enrolled
    # service being strict. For slot Y absent this requires B to be vacant.
    j = next(i for i in range(3) if i != k)
    terms = repair_terms(6, 0)
    assert {t.flux for t in terms} == {0, 3}
    assert 2 * sum(t.amplitude**2 for t in terms if t.flux == 3) == 1
    choices = []
    for b, c in product(range(7), repeat=2):
        if (k == 0 or matched) and b != 0:
            continue
        for shift in (0, 3):
            y = sp.zeros(80, 1)
            y[X] = -3 + shift
            y[LEAVES[j]] -= shift
            y[LEAVES[1]] += CHARGE_THIRDS[b]
            y[LEAVES[2]] += CHARGE_THIRDS[c]
            for i in range(-sum(y)):
                y[i] += 1
            assert sum(y) == 0
            choices.append(y)
    y = sum(choices, sp.zeros(80, 1)) / len(choices)
    return y


def grounded(H):
    r = sp.zeros(H.rows, H.cols)
    r[1:, 1:] = H[1:, 1:].inv(method="DM")
    return r


def static(w):
    D, C = sp.Matrix(w.D), sp.Matrix(w.C)
    full = grounded(D * D.T)
    dual = grounded(C.T * C)
    # The two local return readings are complementary. No coordinate gauge
    # survives the projection on seams.
    assert D.T * full * D + C * dual * C.T == sp.eye(D.cols)
    # Independent balanced localized control. The complete fan supports a
    # neutral start with vanishing exterior field.
    star = sp.zeros(80, 1)
    star[X] = -3
    for i in LEAVES:
        star[i] = 1
    assert full * star == sp.diag(*[-1 if a == X else 0 for a in range(80)])[:, X]
    rows = []
    fixed = {}
    for k, cut in enumerate(w.core):
        d = D[:, cut]
        q = C[cut, :].T
        v = full * d
        R = (d.T * v)[0]
        assert 0 < R < 1 and (q.T * dual * q)[0] == 1 - R
        L = D * D.T - d * d.T
        G = full + v * v.T / (1 - R)
        assert (L * G)[1:, 1:] == sp.eye(79)
        control = G * star
        assert L * control == star
        static_cost = (star.T * control)[0]
        assert static_cost == 3 + 1 / (1 - R)
        fixed[k] = control
        row = dict(
            missing=SLOTS[k],
            edge=w.base.seams[cut],
            resistance=str(R),
            dual_return=str(1 - R),
            star_norm2=round(float(static_cost), 10),
        )
        for conditioned in [False, True]:
            y = sources(k, conditioned)
            phi = G * y
            assert L * phi == y
            local = y[X] + sum(y[i] for i in LEAVES)
            row["B_vacant" if conditioned else "first_strict"] = str(local)
            assert local == (
                -sp.Rational(24, 7) if conditioned or k == 0 else -sp.Rational(27, 7)
            )
        rows.append(row)
    # Switch between the smaller and larger opposite-Y face, looking at
    # cuts surrounding all four owners. Include every external contact.
    field = D.T * (fixed[0] - fixed[2])
    shell = []
    for radius in range(1, max(w.dist.values())):
        inside = {a for a, d in w.dist.items() if d <= radius}
        flows = [
            field[i] * (1 if a in inside else -1)
            for i, (a, b) in enumerate(w.base.seams)
            if (a in inside) != (b in inside)
        ]
        assert flows and sum(flows) == 0
        shell.append(
            dict(
                radius=radius,
                contacts=len(flows),
                positive=sum(bool(a > 0) for a in flows),
                negative=sum(bool(a < 0) for a in flows),
                net=0,
                rms=round(float(np.sqrt(np.mean(np.array(flows, float) ** 2))), 10),
            )
        )
    return dict(cuts=rows, localized_control=shell)


def transfer(w):
    # Exterior marks. No launch or read seam touches the four stock sites.
    faces = [
        i
        for i in range(w.base.faces)
        if min(w.dist[a] for j in w.base.curl[i] for a in w.base.seams[j]) >= 3
    ]
    taps = w.remotes
    horizon = min(nx.radius(nx.Graph(w.chart(i).seams)) for i in w.core)
    assert horizon >= 10
    n = 10
    launches = w.C[:, faces]
    assert np.linalg.norm(launches[w.core]) == 0

    def measured(i):
        c, a, _, _ = w.detector([i])
        e = launches.astype(float)
        b = np.zeros((len(a), len(faces)))
        trace = [e.copy()]
        for _ in range(n):
            b -= (c.T @ e) / a[:, None] / 3
            e += c @ b / 3
            trace.append(e.copy())
        return np.asarray(trace)

    def integer_trace(i):
        # Independent exact seam recurrence. The returned arrays are
        # multiplied by a common denominator to the power of the record.
        chart = w.chart(i)
        c = w.matrix(chart)
        scale = [Fraction(1, 9) / a for a in chart.areas]
        p = lcm(*(a.denominator for a in scale))
        mat = (c * np.array([int(a * p) for a in scale])) @ c.T
        prior = cur = launches.astype(object)
        exact = [cur[taps]]
        for _ in range(n):
            nxt = 2 * p * cur - mat @ cur - (p**2) * prior
            if len(exact) == 1:
                nxt = p * cur - mat @ cur
            prior, cur = cur, nxt
            exact.append(cur[taps])
        return np.array(exact), p

    def projected(i):
        q = w.C[i]
        dual = q / w.A
        v = np.eye(len(w.A))[:, faces]
        prior = v
        trace = [w.C @ v]
        for _ in range(n):
            raw = 2 * v - prior - w.L @ v / w.A[:, None] / 9
            prior, v = v, raw - np.outer(dual, q @ raw) / (q @ dual)
            assert np.max(abs(q @ v)) < 1e-10
            trace.append(w.C @ v)
        return np.asarray(trace)

    measured_traces = []
    steps = []
    scales = []
    for i in w.core:
        e = measured(i)
        assert np.max(abs(e - projected(i))) < 1e-10
        # Laplace domain transfer of the same apparatus. Predict all
        # decisive components with an independent eigensystem of the merge.
        q = w.C[i]
        c, a, lam, V = w.detector([i])
        for mass2 in (1 / 64, 1, 9):
            G = np.linalg.inv(w.L + mass2 * np.diag(w.A))
            vec = G @ q
            compressed = G - np.outer(vec, vec) / (q @ vec)
            assert np.max(abs(compressed @ w.A - 1 / mass2)) < 1e-10
            independent = (V / (lam + mass2)) @ V.T + 1 / (mass2 * a.sum())
            assert np.max(abs(c @ independent @ c.T - w.C @ compressed @ w.C.T)) < 1e-10
        measured_traces.append(e[:, taps, :])
        exact, den = integer_trace(i)
        assert (
            max(
                np.max(abs(np.asarray(a, float) / float(den**j) - b))
                for j, (a, b) in enumerate(zip(exact, e[:, taps, :], strict=True))
            )
            < 1e-10
        )
        steps.append(exact)
        scales.append(den)
    delta = measured_traces[0] - measured_traces[2]
    paired = abs(launches[taps]) == 0

    def arrival(trace):
        actual = trace != 0
        return np.where(actual.any(axis=0), actual.argmax(axis=0), n + 1)

    shift = arrival(steps[0]) - arrival(steps[2])
    assert np.max(arrival(steps[0])) <= n and np.max(arrival(steps[2])) <= n
    arrival_counts = {
        str(a): int(sum(shift[paired] == a)) for a in sorted(set(shift[paired]))
    }
    examples = []
    for a, b in np.argwhere((shift != 0) & paired):
        arrivals = [int(arrival(t)[a, b]) for t in steps]
        examples.append(
            dict(
                launch=faces[b],
                receiver=w.base.seams[taps[a]],
                arrival=arrivals,
                amplitude=[
                    str(Fraction(int(t[k, a, b]), p**k))
                    for t, p, k in zip(steps, scales, arrivals, strict=True)
                ],
            )
        )
    assert np.max(abs(delta[0])) < 1e-10
    observable = abs(delta) > 1e-9
    onset = np.where(observable.any(axis=0), observable.argmax(axis=0), n + 1)
    where = np.argwhere(paired & (onset <= n))
    assert len(where) > 0
    # Use the largest absolute difference among initially blank receivers.
    peak = abs(delta) * paired
    tick, j, k = map(int, np.unravel_index(np.argmax(peak), peak.shape))
    station = taps[j]
    face = faces[k]
    records = np.array([t[:, j, k] for t in measured_traces])
    # Exact replay of the receiver chosen by the finite survey.
    scores = []
    for i, line in zip(w.core, records, strict=True):
        chart = w.chart(i)
        c = sp.Matrix(w.matrix(chart))
        inv = sp.diag(*[sp.Rational(1, r) for r in chart.areas])
        e = sp.Matrix(launches[:, k])
        b = sp.zeros(c.cols, 1)
        values = [e[station]]
        for _ in range(n):
            b -= inv * c.T * e / 3
            e += c * b / 3
            values.append(e[station])
        assert np.max(abs(np.asarray(values, float) - line)) < 1e-10
        scores.append(values)
    first = int(onset[j, k])
    assert all(scores[0][j] == scores[2][j] for j in range(first))
    return dict(
        launch_faces=faces,
        taps=len(taps),
        participant_min_horizon=horizon,
        ticks=n,
        arrival_shift=arrival_counts,
        examples=examples,
        initially_clear=int(paired.sum()),
        distinguished=len(where),
        positive_at_10=int((paired & (delta[-1] > 1e-9)).sum()),
        negative_at_10=int((paired & (delta[-1] < -1e-9)).sum()),
        selected=dict(
            launch=face,
            receiver=w.base.seams[station],
            peak_tick=tick,
            first=first,
            first_difference=str(scores[0][first] - scores[2][first]),
            readings=records.round(10).tolist(),
        ),
    )


def run():
    w = Wiring()
    return dict(meta=inputs(), static=static(w), waves=transfer(w))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    result = run()
    if args.verify:
        assert matches(HERE / "static.json", result)
        print("Verified three static projections and the exterior optical response.")
    else:
        print(json.dumps(result, indent=2))
