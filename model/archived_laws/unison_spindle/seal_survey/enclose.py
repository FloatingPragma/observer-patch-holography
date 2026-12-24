"""Second calculation from the actual tip history with interval matrix arithmetic."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
from flint import acb, acb_mat, arb, arb_mat, ctx

from .. import clock_trial
from ..conditional_entropy import interval as iv
from ..wall_clock import replication
from . import records

PAIRS = list(combinations(range(3), 2))


def inputs(info, tape, signs, row):
    m = iv.pair.reader.layout(info)
    home = row["home"]
    idx = []
    for j in info["partners"][home]:
        (edge,) = np.flatnonzero((m.pair == sorted((j, home))).all(axis=1))
        idx.append((int(edge), 1 if home < j else -1))
    last = int(np.max(np.flatnonzero(signs[:-1, home] != 0) + 1, initial=0))
    if last != row["last_before"]:
        raise ValueError("changed preparation")
    phase = [iv.rays(int(m.port[e])) for e, _ in idx]
    tick = iv.tick()
    unit = iv.eye()
    v = acb_mat([[1], [0], [0], [1], [0]]) / arb(2).sqrt()

    def setting(t, j):
        e, side = idx[j]
        return (
            side
            * (arb(float(tape["lo"][t, e])) - arb(float(tape["hi"][t, e])))
            / arb(12).sqrt()
        )

    for t in range(last, len(signs) - 1):
        v = tick * v
        for j, (p, q) in enumerate(phase):
            z = acb(0, setting(t, j)).exp()
            v = (unit + p * (z - 1) + q * (z.conjugate() - 1)) * v
    v = tick * v
    a = acb_mat([[1, 0, 0, acb(0, -1) if home % 2 else 1, 0]]) / arb(2).sqrt()
    for _ in range(row["delay"]):
        a = a * tick
    return v, a, phase, [abs(setting(-1, j)) for j in range(3)]


def derivatives(data, sign):
    v, a, phase, x = data
    blocks = []
    for r, (p, q), angle in zip(sign, phase, x, strict=True):
        z = acb(0, r * angle).exp()
        u = p * z
        w = q * z.conjugate()
        blocks.append((iv.eye() - p - q + u + w, (u - w) * acb(0, r), -u - w))

    def amp(*cols):
        h = v
        for j, b in enumerate(blocks):
            h = b[cols.count(j)] * h
        return (a * h)[0, 0]

    y = amp()
    p = abs(y) ** 2
    if not (0 < p and p < 1):
        raise ArithmeticError("singular sign")
    scale = (p * (1 - p)).sqrt()
    da = [amp(i) for i in range(3)]
    dp = [2 * (z * y.conjugate()).real for z in da]
    J = [d / scale for d in dp]
    H = []
    for i in range(3):
        for j in range(3):
            d2 = 2 * (amp(i, j) * y.conjugate() + da[i] * da[j].conjugate()).real
            H.append(d2 / scale + (2 * p - 1) * dp[i] * dp[j] / (2 * scale**3))
    return J, H


def parts(data, stake):
    groups = []
    for branch in (stake, 1 - stake):
        rows = [
            derivatives(data, (*s, 2 * branch - 1)) for s in product((-1, 1), repeat=2)
        ]
        j, h = map(lambda z: arb_mat(list(z)), zip(*rows, strict=True))
        groups.append(
            (j.transpose() * j / 8, j.transpose() * h / 8, h.transpose() * h / 8)
        )
    return list(zip(*groups, strict=True))


def numerator(terms, q):
    g, gamma, second = [a + b * q for a, b in terms]
    det = g.det()
    if not det > 0:
        raise ArithmeticError("cannot invert metric")
    adj = g.inv() * det
    B = second * det - gamma.transpose() * adj * gamma
    value = arb(0)
    for (i, j), (k, l1) in product(PAIRS, repeat=2):
        value += (
            2
            * (adj[i, k] * adj[j, l1] - adj[i, l1] * adj[j, k])
            * (B[3 * i + k, 3 * j + l1] - B[3 * i + l1, 3 * j + k])
        )
    return det, value


def check(terms):
    ref = arb(1) / 2
    step = arb(1) / 16
    det, F = numerator(terms, ref)
    derivative = [arb(0), arb(0)]
    # Exact differentiation for degree <=8 at the centre of nine equispaced nodes.
    for i, (a, b) in enumerate([(4, 5), (-1, 5), (4, 105), (-1, 280)], 1):
        plus = numerator(terms, ref + i * step)
        minus = numerator(terms, ref - i * step)
        for j in (0, 1):
            derivative[j] += a * (plus[j] - minus[j]) / (step * b)
    R = F / det**3
    slope = (derivative[1] - 3 * F * derivative[0] / det) / det**3
    D = terms[0][1].det()
    if not (abs(slope) > 0 and D > 0):
        raise ArithmeticError("refine the intervals")
    return dict(det=det, response_det=D, R=R, slope=slope)


def one(arg):
    job, entry, expect = arg
    _, key, base, row = job
    if base is None:
        _, _, info, tape, signals, _ = replication.deliveries(row)
        signs = signals[:, :, 0]
    else:
        info, tape, signs = clock_trial.read(base, key, row)
    with ctx.workprec(640):
        res = check(parts(inputs(info, tape, signs, entry), entry["stake"]))
        for k in ("det", "R", "slope"):
            np.testing.assert_allclose(float(res[k]), expect[k], rtol=1e-8, atol=1e-10)
        return key, {k: v.str(14) for k, v in res.items()}


def run(root, extra):
    data = json.loads((records.HERE / "records.json").read_bytes())["cases"]
    ref = json.loads((records.HERE / "geometry.json").read_bytes())["cases"]
    jobs = [
        (z, data[z[1]]["tip"], ref[z[1]]["reference"])
        for z in records.tasks(root, extra)
        if z[0] != "sample_loom" and z[1] in ref
    ]
    with ProcessPoolExecutor(max_workers=2) as pool:
        out = dict(pool.map(one, jobs))
    if out.keys() != ref.keys():
        raise ValueError("missing cases")
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("extra", type=Path)
    args = p.parse_args()
    report = run(args.root, args.extra)
    print("enclosed", len(report))
    (records.HERE / "enclosures.json").write_text(json.dumps(report, indent=1) + "\n")
