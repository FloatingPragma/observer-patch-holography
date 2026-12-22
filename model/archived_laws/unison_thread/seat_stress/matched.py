"""Read paired deliveries, including meters omitted from the compact contact packets."""

import json
from math import sqrt

import numpy as np

from ..reader import arrangements, field
from ..seat_joint import phase_run, run
from .forecast import circuits, path


def same(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=1e-9)


def norm(a):
    return float(np.max(np.abs(a)))


def verify(sample, case):
    if run.old.feedback.full_digest(sample) != case["full"]:
        raise ValueError("not the settled history")
    law = run.s.law
    law.audit(*sample)
    for receipt in case["seals"]:
        head, tape, _, seal = law.deliver(*sample, receipt["receiver"])
        if (
            "seed" in head
            or receipt != seal
            or seal["active_sha256"] != case["seals"][0]["active_sha256"]
        ):
            raise ValueError("different delivery")
    # Reconstruct the two remote receivers from the original full settlement.
    # Their local seal hashes did not enter the earlier eight-case manifest.
    more = []
    for home in (109, 110):
        head, tape, _, seal = law.deliver(*sample, home)
        if "seed" in head or seal["active_sha256"] != case["seals"][0]["active_sha256"]:
            raise ValueError("different remote copy")
        more.append(seal)
    return head, tape, more


def deliveries():
    prior = json.loads((run.VIEW / "manifest.json").read_bytes())
    for i in range(8):
        case = prior["cases"][f"{i:03}"]
        if case["setting"] != ["mask", i]:
            raise ValueError("wrong treatment")
        with run.opening(("mask", i)):
            sample = run.s.law.simulate(2, run.SEED, late=True)
        yield verify(sample, case)


def phase_check():
    prior = json.loads((phase_run.VIEW / "manifest.json").read_bytes())
    controls = []
    for i in range(10):
        k = f"{128 * i:04}"
        case = prior["cases"][k]
        sample = phase_run.execute(None, phase_run.BOOK[k])
        head, tape, _ = verify(sample, case)
        if phase_run.common(sample) != case["common"]:
            raise ValueError("phase background")
        controls.append(
            [tape["rate"][3], tape["close"][3], (tape["lo"][4] + tape["hi"][4]) / 2]
        )
    return {
        name: norm(np.ptp(np.stack(values), axis=0))
        for name, values in zip(
            ("loops4", "close4", "opening5"), zip(*controls), strict=True
        )
    }


def delta(x):
    return x - x[0]


def inner(e, b):
    return float(np.vdot(e, b).real / 5)


def potential(weight, loops):
    return (1 - (loops[..., 0] + loops[..., 2]) / 5) @ weight


def model(mesh, opening, currents, weight):
    # Use only the first pair contrasts and three gain reports per edge.
    trace, e, b = list(path(mesh, opening, currents))[-1]
    kinetic = inner(e, e) / 2
    v = float(potential(weight, trace))
    correction = -field.H * inner(e, b) / 2
    return trace, [kinetic, v, correction, kinetic + v + correction]


def groups(words):
    labels = []
    for expected in ([0, 0, 40, 40], [10, 30], [12, 28]):
        ids = np.flatnonzero(np.isin(words, expected))
        np.testing.assert_array_equal(np.sort(words[ids]), expected)
        labels.append(ids)
    return labels


def differences(values, cuts):
    return np.diff(np.stack([values[idx].mean(axis=0) for idx in cuts]), axis=0)


def check_stocks(mesh, g, cuts, lower, higher, final, offers):
    if tuple(mesh.pair[310]) != (105, 107):
        raise ValueError("different contact")
    np.testing.assert_array_equal(np.flatnonzero(np.ptp(g, axis=0)), [168, 308, 310])
    # All single-site endpoint distributions, even site-dependent prices.
    same(differences(np.eye(3)[final], cuts), 0)
    # All one-edge electric offsets cancel in these balanced differences.
    same(differences(g, cuts), 0)
    same(differences(offers, cuts), 0)
    same(differences(np.eye(3)[g[:, [168, 308]] + 1], cuts), 0)
    # Joint incoming and outgoing pair laws agree between C and B.
    for codes in (
        3 * lower[:, 310] + higher[:, 310],
        3 * final[:, 105] + final[:, 107],
    ):
        same(differences(np.eye(9)[codes], cuts)[1], 0)


def budget(mesh, gain, cuts, close, opening, rates, fitted, terms, weight):
    # Equal mean gain kills common noise cross terms in both electric squares.
    same(delta(close), delta(gain))
    same(delta(opening), delta(gain))
    same(delta(rates), delta(fitted))
    electric = differences((close**2).sum(1) / 12, cuts)
    alternative = differences((opening**2).sum(1) / 12, cuts)
    potential_change = differences(potential(weight, rates), cuts)
    dv, dw = potential_change
    k, v, corr, full = differences(terms, cuts).T
    same(k, electric)
    same(k, alternative)
    same(k, [0, 1 / 12])
    same(v, potential_change)
    if abs(dv) < 1e-9:
        raise ValueError("unresolved potential")
    return dict(
        order=["B-A", "C-B"],
        closing_electric=electric.tolist(),
        opening_electric=alternative.tolist(),
        measured_wilson=potential_change.tolist(),
        predicted_wilson=v.tolist(),
        total=(electric + potential_change).tolist(),
        model_correction=corr.tolist(),
        model_Hstar=full.tolist(),
        scale_free_floor=float(abs(dv) / (12 * (abs(dv) + abs(dw)))),
        highest_loop_error=norm(delta(rates) - delta(fitted)),
        strongest_loop_shift=norm(delta(rates)),
        changed_rings=np.flatnonzero(
            np.max(np.abs(delta(rates)), axis=(0, 2)) > 1e-9
        ).tolist(),
        changed_edges=[
            dict(edge=int(i), homes=mesh.pair[i].tolist())
            for i in np.flatnonzero(np.ptp(gain, axis=0))
        ],
    )


def detector(home, d, c, weight, loops, g4, o4, o5, close):
    seams = np.array([173, 171, 470]) if home == 110 else np.flatnonzero(d[home])
    sign = d[home, seams]
    if not np.all(abs(sign) == 1):
        raise ValueError("wrong address")
    # F = -h central(gradient). Incident loops alone enter this local version.
    rings = np.flatnonzero(c[:, seams].any(axis=1))
    readings = loops[:, rings]
    y = (2 * readings[..., 1] - 3 * readings[..., 3]) / 5
    f = -field.H * delta(y * weight[rings]) @ c[np.ix_(rings, seams)] * sign
    old, gain, measured, other = (
        delta(v[:, seams]) * sign for v in (o4, g4, o5, close)
    )
    same(old, 0)
    same(old + gain + f, measured)
    same(other, measured)
    same(f.sum(1), 0)

    def rank(v):
        return int(np.linalg.matrix_rank(v, tol=1e-9))

    result = dict(
        seams=seams.tolist(),
        rings=rings.tolist(),
        raw=measured.tolist(),
        gain=gain.tolist(),
        forecast=f.tolist(),
        raw_rank=rank(measured),
        corrected_rank=rank(measured - gain),
        error=norm(measured - old - gain - f),
        closing_error=norm(other - old - gain - f),
        no_loop=norm(measured - old - gain),
        reversed_loop=norm(measured - old - gain + f),
        no_gain=norm(measured - old - f),
    )
    return result, measured, measured - gain


def geometry(a, j, cuts, raw, corrected):
    def where(x, gain):
        return np.flatnonzero((a == x) & (j == gain))[0]

    base = where(0, 0)
    trans = corrected - corrected[base]
    u = 3 * trans[where(1, 0), 0]
    plus = 3 * trans[where(0, 1), 2]
    minus = 3 * trans[where(1, -1), 2]
    x = a * u
    y = np.select([j == 1, j == -1], [plus, minus])
    same(trans, np.column_stack((x, -x - y, y)) / 3)
    same(
        raw - raw[base] - trans,
        np.column_stack([np.zeros(8), -(j == 1).astype(float), np.zeros(8)]),
    )
    rows = []
    for f in [0.25, 0.5, 0.75]:
        p = np.full(8, (1 - f) / 4)
        p[cuts[0]] = f / 4

        def cov(v):
            z = v - p @ v
            return (z.T * p) @ z

        area = sqrt(np.prod(np.linalg.eigvalsh(cov(corrected))[-2:]))
        volume = sqrt(np.linalg.det(cov(raw)))
        same(area, sqrt(u**2 * (plus**2 + minus**2) * (1 - f * f) / 864))
        same(volume, abs(u * minus) * (1 - f * f) / 144)
        rows.append(
            dict(f=f, corrected_area=area, raw_volume=volume, allowance=f * np.log(2))
        )
    return dict(u=u, plus=plus, minus=minus, rows=rows)


def panel():
    heads, tapes, seals = zip(*deliveries())
    inputs = [arrangements(h, t["lab"]) for h, t in zip(heads, tapes, strict=True)]
    mesh = inputs[0][0]
    d, c = circuits(mesh)
    weight = 6 / abs(c).sum(1)
    left, right, a, b, x = [np.stack(v) for v in list(zip(*inputs))[1:]]
    gain = x - a
    final = np.empty((8, mesh.n), dtype=int)
    for i, (_, _, _, lo, hi, end) in enumerate(inputs):
        final[i] = np.asarray(heads[i]["initial_loads"]) + d @ (end[:3] - lo[:3]).sum(0)
    same(left[:, 2, 310], 2)
    same(right[:, 2, 310], 2)
    word = (27 * a + 9 * b + 3 * x + a + b - x)[:, 2, 310]
    cuts = groups(word)

    def col(k, t):
        return np.stack([m[k][t - 1] for m in tapes])

    def opening(t):
        return (col("lo", t) + col("hi", t)) / 2

    initial = col("lo", 1) - col("hi", 1)
    same(delta(initial), 0)
    same(delta(gain[:, :2]), 0)
    check_stocks(
        mesh,
        gain[:, 2],
        cuts,
        a[:, 2],
        b[:, 2],
        final,
        np.stack([col("lo", 3), col("hi", 3)], axis=1),
    )
    fitted, terms = zip(
        *(model(mesh, z, g[:3], weight) for z, g in zip(initial, gain, strict=True))
    )
    rates = col("rate", 4)
    result = budget(
        mesh,
        gain[:, 2],
        cuts,
        col("close", 3),
        opening(4),
        rates,
        np.stack(fitted),
        np.array(terms),
        weight,
    )
    receivers = {}
    for home in (109, 110):
        out, raw, corrected = detector(
            home,
            d,
            c,
            weight,
            rates,
            gain[:, 3],
            opening(4),
            opening(5),
            col("close", 4),
        )
        receivers[str(home)] = out
    return dict(
        words=word.tolist(),
        budget=result,
        receivers=receivers,
        geometry=geometry(a[:, 2, 310], gain[:, 2, 310], cuts, raw, corrected),
        seals=seals,
        phase_spread=phase_check(),
    )


if __name__ == "__main__":
    print(json.dumps(panel(), indent=1, allow_nan=False))
