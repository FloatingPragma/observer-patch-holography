"""Score phase, work and the axial populations from the delivered words and signs."""

from math import exp, pi, sin, sqrt
import json
import numpy as np
from ...chime import ports
from ...unison_reply import packet
from .. import cross, cross_read, payment, predict
from . import acquire as run

# Fixed detector calibration, calculated without the outcome generator.
BASIS = np.linalg.matrix_power(predict._tick(), 2)[:, [0, 3]]
T, D = BASIS.T
AXIS = np.r_[ports.N[1], 0j, 0j]
AXIAL = abs(np.vdot(AXIS, T)) ** 2 / 2
PAIRED = {12: T, 3: (T + 1j * D) / sqrt(2)}


def quadrature(p, e):
    u = float(np.linalg.norm(ports.P[p] @ T) ** 2)
    v = float(np.linalg.norm(ports.Q[p] @ D) ** 2)
    return (u + v - 2 * u * v) * sin(e / 3) + u * v * sin(2 * e / 3)


def level(j):
    return 2 * sin(j * pi / 6) / 5


def population(p, e):
    return float(abs(np.vdot(AXIS, ports.pulse(p, e / 3) @ T)) ** 2 / 2)


def check(arm, p, j, reference, probe):
    i, t, h = arm
    if i != reference[0] or not np.array_equal(t["lab"], reference[1]["lab"]):
        raise ValueError("path or loads changed")
    if h[0, 2] or h[0, 3] or list(np.flatnonzero(h[1])[[2, 4]]) != [3, 9]:
        raise ValueError("unexpected sign mask")
    if list(cross_read.gains(arm)[:, 2]) != [0, 1]:
        raise ValueError("work convention")
    own = (t["lo"] - t["hi"]) / sqrt(12)
    expected = np.sign(reference[1]["lo"] - reference[1]["hi"]) * 2 * pi
    expected[0, 3 if p == 1 else 4] += (-1 if p == 1 else 1) * j * pi / 6
    np.testing.assert_allclose(own, expected, rtol=0, atol=1e-12)
    detector = {12: T, 3: AXIS, 9: AXIS} if probe else {**PAIRED, 9: predict.native(9)}
    for site, ray in detector.items():
        np.testing.assert_allclose(t["view"][1, site], ray, rtol=0, atol=1e-12)
    # Independent path calculation uses no actual detector outcomes in its forecast.
    basis = predict.directions((i, t, None))
    before, after, end = payment.passage(arm)
    e = level(j)
    np.testing.assert_allclose(basis[12], BASIS, rtol=0, atol=2e-12)
    for origin, output, sgn in ((15, basis[3], 1), (8, end, -1)):
        expected = ports.pulse(p, sgn * e / 3) @ BASIS
        for got, target in (
            (before[origin], BASIS),
            (after[origin], expected),
            (output, expected),
        ):
            np.testing.assert_allclose(got, target, rtol=0, atol=2e-12)
    table = predict.joint(basis, detector)
    if probe:
        if abs(table[:, 0].sum() - population(p, e)) > 1e-12:
            raise ValueError("clock projection")
    elif abs(2 * table.trace() - 1 + quadrature(p, e)) > 1e-12:
        raise ValueError("phase forecast")


def observations():
    reference = cross.calibration()[-1]
    data = {key: [] for key in run.SERIES}
    brackets = {key: np.array([[0.0, 1.0], [0.0, 1.0]]) for key in run.SCANS}
    changes = {}
    for p, j, k, probes, arm in run.load():
        _, t, h = arm
        name = p, j
        check(arm, p, j, reference, k >= run.N)
        prior = h[0].tolist()
        if changes.setdefault(name, prior) != prior:
            raise ValueError("changed earlier sign")
        if k < run.N:
            if probes is not None or len(data[name]) != k:
                raise ValueError("unexpected probe")
            m = (t["lo"][1, 2] + t["hi"][1, 2]) / 2
            data[name].append([float(m / 6 + 1 / 12), int(h[1, 12]), int(h[1, 3])])
        else:
            b = brackets[name]
            if not np.array_equal(probes, b.mean(axis=1)):
                raise ValueError("changed detector bisection")
            b[[0, 1], (h[1, [3, 9]] < 0).astype(int)] = probes
    return data, brackets, changes


def trial_stats(data):
    groups = []
    pooled = []
    work = {}
    n = run.N
    se = sqrt(3 / n) / 6
    for (p, j), cases in data.items():
        if len(cases) != n:
            raise ValueError("incomplete series")
        cost, a, b = np.array(cases).T
        w = float(cost.mean())
        work[p, j] = w
        r = -a * b
        if j:
            pooled.extend(np.sign(j) * r)
        counts = np.zeros((2, 2), dtype=int)
        np.add.at(counts, ((a < 0).astype(int), (b < 0).astype(int)), 1)
        groups.append(
            dict(
                p=p,
                j=j,
                counts=counts.tolist(),
                work=w,
                se=se,
                target_work=1 / 12 + level(j) / 6,
                minus_ab=float(r.mean()),
                se_ab=float(r.std(ddof=1) / sqrt(n)),
                target=quadrature(p, level(j)),
            )
        )
    diffs = []
    for p in (1, 5):
        delta = (work[p, 3] - work[p, -3]) / 2
        e = 6 * delta
        uncertainty = 3 * se / sqrt(2)
        diffs.append(
            dict(
                port=p,
                half_gap=delta,
                se=se / sqrt(2),
                target=1 / 15,
                band=[delta - uncertainty, delta + uncertainty],
                from_work=quadrature(p, e),
                from_work_band=[
                    quadrature(p, e + sign * 6 * uncertainty) for sign in (-1, 1)
                ],
            )
        )
    x = np.array(pooled)
    mean = float(x.mean())
    pooled = dict(
        n=len(x),
        mean=mean,
        se=float(x.std(ddof=1) / sqrt(len(x))),
        target=sum(quadrature(p, 0.4) for p in (1, 5)) / 2,
        from_work=sum(d["from_work"] for d in diffs) / 2,
        from_work_band=np.mean([d["from_work_band"] for d in diffs], axis=0).tolist(),
        upper_tail=exp(-len(x) * max(0, mean) ** 2 / 2),
    )
    return dict(groups=groups, work_contrasts=diffs, phase=pooled)


def minus(a, b):
    return np.asarray(a) - np.asarray(b)[::-1]


def clock(brackets):
    rows = []
    for (p, j), b in brackets.items():
        e = level(j)
        target = np.array([population(p, e), population(p, -e)])
        rows.append(
            dict(
                p=p,
                j=j,
                plus=b.tolist(),
                expected=target.tolist(),
                debit_over_scale=(b.sum(0) - 2 * AXIAL).tolist(),
            )
        )
    comparisons = []
    for p in (1, 5):
        for j in (1, 3):
            pos = brackets[p, j]
            neg = brackets[p, -j]
            one = minus(pos[0], neg[0]) / 2
            both = minus(pos.sum(0), neg.sum(0)) / 2
            for eps in (1e-9, 0.001):
                pad = np.array([-eps, eps])
                comparisons.append(
                    dict(
                        p=p,
                        j=j,
                        tolerance=eps,
                        half_gap_3=(one + pad).tolist(),
                        half_gap_sum=(both + 2 * pad).tolist(),
                    )
                )
    return dict(axial=float(AXIAL), rows=rows, contrasts=comparisons)


def report():
    data, brackets, prior = observations()
    return dict(
        receipt=packet.digest(run.BOOK),
        settled=sum(map(len, data.values())) + len(brackets) * run.STEPS,
        changes=[
            dict(p=p, j=j, sites=np.flatnonzero(np.array(x) != prior[1, 0]).tolist())
            for (p, j), x in prior.items()
        ],
        **trial_stats(data),
        clock=clock(brackets),
    )


if __name__ == "__main__":
    print(json.dumps(report(), allow_nan=False, indent=1))
