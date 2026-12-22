"""A two-setting statistic for extra motion phase, including random shifts.

Run alongside axial.py. Equal numbers of copies use the two settings.
"""

import json
from math import exp, pi, sqrt

from flint import arb, ctx
import numpy as np

from model.candidate_laws.duet import candidate as d
from model.candidate_laws.duet.openwave.flight.certificate import geometric, adj

if __package__:
    from . import axial
else:
    import axial

GAMMA = axial.GAMMA
PRICES = list(axial.PRICES) * 6 + [4]


def calibration(sign, reference):
    # The generator is the common 0-6 hold. The last turn is on 0-4.
    mesh = axial.apparatus()[0][0]
    assert mesh.port[mesh.pair.tolist().index([0, 6])] == 0
    assert mesh.port[mesh.pair.tolist().index([0, 4])] == 5
    v = np.eye(5, dtype=complex)
    a = (v[0] + v[3]) / sqrt(2) if reference else d.pulse(0, sign * pi / 6) @ v[0]
    low = a * v[0]
    high = a - low
    if reference:
        high = -high  # outgoing strict minus, opposite hand upper
    weights = np.array([np.vdot(b, b).real for b in (low, high)])
    matrices = []
    populations = []
    Y = np.diag([1, 0, 0, -1 if reference else 1, 0])
    for j in (0, 1):
        turn = d.pulse(5, (2 * j - 1) * pi / 6)
        B = d.basis(4)
        read = B @ Y @ B.conj().T
        if reference:
            read *= (2 * sqrt(22) + 2) / 15
        u, v = turn @ low, turn @ high
        cross = 2 * (u.conj() @ read @ v)
        populations.append([(b.conj() @ read @ b).real for b in (u, v)])
        matrices.append([cross.real, cross.imag])
    return weights, np.array(populations), np.array(matrices)


def overlap(gap):
    values = []
    for q, t in zip(PRICES, [*PRICES[:-1], 3], strict=True):
        a, b = exp(-q / 16), exp((gap - q) / 16)
        r = exp((GAMMA - t) / 16)
        values.append(
            r * sqrt(a * b) / (1 - sqrt((1 - a) * (1 - b)) - (1 - r) * sqrt(a * b))
        )
    return float(np.prod(values))


def interval(sign):
    """Check the sharp detector and the total weight in 192-bit balls."""
    with ctx.workprec(192):
        _, g, U, P = geometric()
        a = U[0][int(sign > 0)] * g
        x, y = P[0] * a, P[1] * a
        c = []
        for j in (0, 1):
            u, v = [(adj(g) * U[5][j] * b)[0, 0] for b in (x, y)]
            c.append(2 * u.conjugate() * v)
        det = c[0].real * c[1].imag - c[0].imag * c[1].real
        assert not det.contains(0)
        gamma = (arb(5).sqrt() + 3) / 2
        weights = []
        for gap in (1, gamma):
            total = arb(1)
            for q, t in zip(PRICES, [*PRICES[:-1], 3], strict=True):
                a = (-arb(q) / 16).exp()
                b = ((gap - arb(q)) / 16).exp()
                r = ((gamma - arb(t)) / 16).exp()
                root = (a * b).sqrt()
                total *= r * root / (1 - ((1 - a) * (1 - b)).sqrt() - (1 - r) * root)
            assert total > 0 and total < 1 and total.rad() < arb("1e-49")
            weights.append(float(total))
        return float(det), weights


def charges(reference):
    gap = GAMMA if reference else 1
    return np.array([0, gap]), gap


def read(record, reference):
    """Only the sign's paired answers, their request groups and reader 4's tag."""
    travelling = 0
    trace = []
    graph = axial.apparatus()[0][0]
    final = None
    for kind, address, choice, attempts in record:
        pair = graph.pair[address].tolist()
        if travelling not in pair:
            continue
        pos = pair.index(travelling)
        assert all(w[:2] != "RR" for w in attempts[:-1]) and attempts[-1][:2] == "RR"
        if pair == [0, 4]:
            assert len(attempts[-1]) == 6
            final = int(attempts[-1][-1])
        if pair != [0, 6] or kind != "load":
            trace.append("".join(w[pos] for w in attempts))
        if len(attempts[-1]) == 4:
            travelling = pair[1 - pos]
    assert final in range(5) and len(trace) == len(PRICES) and travelling == 0
    return trace, int(final == 0) + (-1 if reference else 1) * int(final == 3)


def statistic(sign, reference, j, record):
    """Return the observed, complex, clock-corrected score and its ideal mean."""
    w, B, M = calibration(sign, reference)
    trace, Y = read(record, reference)
    levels, gap = charges(reference)
    count = 0
    logs = np.zeros(2)
    for q, replies in zip(PRICES, trace, strict=True):
        p = np.exp((levels - q) / 16)
        k = replies.count("R")
        logs += k * np.log(p) + replies.count("W") * np.log1p(-p)
        count += k
    g = np.exp(logs - max(logs))
    Z = w @ g
    L = sqrt(g[0] * g[1]) / Z
    baseline = B @ g / Z
    angle = gap * count / 16
    inverse = np.linalg.inv(M)
    z = (inverse[0] + 1j * inverse[1]) * np.exp(-1j * angle)
    report = 2 * z[j] * (Y - baseline[j])
    # Recover a shift of arbitrary sign on each individual archived word.
    for delta in [0.0, 1 / 16, -0.75, sign * 5 / 3]:
        phase = angle + delta
        mean = baseline + L * M @ np.array([np.cos(phase), np.sin(phase)])
        assert max(abs(mean)) < 1
        axial.close(z @ (mean - baseline), L * np.exp(1j * delta))
    return [float(report.real), float(report.imag), float(L), count]


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    inputs = json.loads(axial.RECEIPT.read_text())
    rows = []
    for raw in inputs:
        sign = raw["sign"]
        reference = raw["control"]
        w, B, M = calibration(sign, reference)
        delta = sign * 5 / 3 if raw["trip"] and reference else 0.0
        n = overlap(GAMMA if reference else 1)
        det, weights = interval(sign)
        axial.close(weights[int(reference)], n)
        if not reference:
            axial.close(det, np.linalg.det(M))
        scores = [statistic(sign, reference, j, r) for j, r in enumerate(raw["trials"])]
        # Independent forward sum without demodulation, using the ordinary
        # complex geometric ratio per request. Compare all integrated means.
        gap = GAMMA if reference else 1
        v = complex(1.0)
        for q, t in zip(PRICES, [*PRICES[:-1], 3], strict=True):
            a, b = exp(-q / 16), exp((gap - q) / 16)
            r = exp((GAMMA - t) / 16)
            z = sqrt(a * b) * np.exp(1j * gap / 16)
            v *= r * z / (1 - sqrt((1 - a) * (1 - b)) - (1 - r) * z)
        c = v * np.exp(1j * delta)
        axial.close(
            B.sum(axis=1) + M @ [c.real, c.imag],
            axial.contrast(np.array(raw["tags"]), reference),
        )
        rows.append(
            dict(
                sign=sign,
                reference=reference,
                trip=raw["trip"],
                determinant=float(np.linalg.det(M)),
                visibility=n,
                predicted=[n * np.cos(delta), n * np.sin(delta)],
                sample=scores,
            )
        )
    assert len(rows) == 8
    return rows


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
