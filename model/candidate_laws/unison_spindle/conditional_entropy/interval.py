"""Enclose the terminal pair probabilities on the first new delivered record."""

from functools import lru_cache
import json

from flint import acb, acb_mat, arb, ctx
import numpy as np

from .. import clock_trial
from . import generate, pair


def eye():
    return acb_mat(np.eye(5, dtype=int).tolist())


def adjoint(a):
    return a.conjugate().transpose()


def axis(k, g):
    xyz = {0: (0, 1, g), 1: (1, g, 0), 5: (g, 0, 1)}[k]
    return [arb(a) / (1 + g * g).sqrt() for a in xyz]


def rays(k):
    a = axis(k, (1 + arb(5).sqrt()) / 2)
    x, y, z = a
    u, v, w = axis(k, (1 - arb(5).sqrt()) / 2)
    p = acb_mat(5, 5)
    q = acb_mat(5, 5)
    cross = [[0, -z, y], [z, 0, -x], [-y, x, 0]]
    for i in range(3):
        for j in range(3):
            p[i, j] = acb(int(i == j) - a[i] * a[j], -cross[i][j]) / 2
    q[3, 3], q[4, 4] = (1 + w) / 2, (1 - w) / 2
    q[3, 4], q[4, 3] = acb(u, -v) / 2, acb(u, v) / 2
    return p, q


def tick():
    low = arb.pi() / 6
    high = low * (3 + arb(5).sqrt()) / 2
    unit = eye()
    t = acb_mat(5, 5)
    axis1 = axis(1, (1 + arb(5).sqrt()) / 2)
    for i in range(3):
        for j in range(3):
            t[i, j] = int(i == j) - axis1[i] * axis1[j]
    double = acb_mat(5, 5)
    double[3, 3] = double[4, 4] = 1
    return unit + t * (acb(0, -low).exp() - 1) + double * (acb(0, -high).exp() - 1)


def record(base):
    key = generate.KEYS[0]
    book = json.loads((generate.HERE / "spindle.json").read_bytes())
    return clock_trial.read(base, key, book[key])


def coefficients(info, tape):
    """Follow the two incoming hands back through each documented exchange."""
    mesh, ask, t, e, homes, _, _ = pair.design(info, tape)
    if (t[0], e[0], *homes[0]) != (1, 4, 0, 64):
        raise ValueError("different selected encounter")
    edge = int(e[0])
    unit = eye()
    digit = pair.words(info, mesh)
    gain = digit[:, :, 2] - digit[:, :, 0]
    moved = (gain != 0) & (digit[:, :, :2].sum(2) % 2 == 1)
    if moved[1, edge] or not np.all(ask[1, homes[0]]):
        raise ArithmeticError("nonlocal terminal reading")
    phases = {k: rays(k) for k in (0, 1, 5)}

    def angle(write, j):
        return (
            arb(float(tape["lo"][write, j])) - arb(float(tape["hi"][write, j]))
        ) / arb(12).sqrt()

    @lru_cache(None)
    def turn(write, j):
        p, q = phases[mesh.port[j]]
        z = acb(0, angle(write, j)).exp()
        return unit + p * (z - 1) + q * (z.conjugate() - 1)

    @lru_cache(None)
    def link(write, j):
        if write == 0:
            return turn(0, j)
        if write != 1:
            raise ValueError("only the first link update is needed")
        total = acb_mat(5, 5)
        seen = 0
        for _, ids, reverse in mesh.rings:
            for row, k in zip(*np.where(ids == j), strict=True):
                signed = [
                    adjoint(turn(0, int(a))) if back else turn(0, int(a))
                    for a, back in zip(ids[row], reverse[row], strict=True)
                ]
                left = unit
                right = unit
                for m in signed[:k]:
                    left = m * left
                for m in signed[k + 1 :]:
                    right = m * right
                rest = left * right
                value = -signed[k] * rest if reverse[row, k] else rest * signed[k]
                total += value * (arb(6) / len(signed))
                seen += 1
        if seen != 2:
            raise ValueError("incomplete loops")
        g = (total - adjoint(total)) * (arb(1) / 2)
        g = g - unit * (g.trace() / 5)
        Y = acb_mat(5, 5)
        for k in range(5):
            Y[k, k] = acb(0, arb(1) / 3 if k < 3 else -arb(1) / 2)
        drift = ((Y * int(gain[0, j]) - g * (arb(1) / 3)) * (arb(1) / 3)).exp()
        return turn(0, j) * drift

    reset = acb_mat([[1], [0], [0], [1], [0]]) * (1 / arb(2).sqrt())
    step = tick()
    lookup = {
        (int(i), int(slot)): (j, end)
        for j in range(len(mesh.pair))
        for end, (i, slot) in enumerate(zip(mesh.pair[j], mesh.slot[j], strict=True))
    }

    @lru_cache(None)
    def before(write, i, k):
        if k == 0:
            start = (
                reset if write == 0 or ask[write - 1, i] else before(write - 1, i, 3)
            )
            return step * start
        j, end = lookup[i, k - 1]

        def at(side):
            home = int(mesh.pair[j, side])
            position = int(mesh.slot[j, side])
            gate = turn(write, j)
            return (adjoint(gate) if side else gate) * before(write, home, position)

        if not moved[write, j]:
            return at(end)
        u = link(write, j)
        return (u if end else adjoint(u)) * at(1 - end)

    p, q = phases[mesh.port[edge]]
    result = []
    for home in homes[0]:
        hand = before(1, int(home), 2)

        def project(mat):
            answer = mat * hand
            return (answer[0, 0] + answer[3, 0]) / arb(2).sqrt()

        # Both measurement bases here are even. Home 64 sees the adjoint.
        if home % 2:
            raise ValueError("changed basis")
        a, b = project(p), project(q)
        if home == 64:
            a, b = b, a
        result.append((project(unit - p - q), a, b))
    x = angle(1, edge)
    if not x > 0:
        raise ArithmeticError("unexpected orientation")
    return x, result


def probability(coeff, x):
    c, a, b = coeff
    z = acb(0, x).exp()
    return abs(c + a * z + b * z.conjugate()) ** 2


def stencil():
    step = arb(3) / 10
    w = [arb(1), arb(-3), arb(3), arb(-1)]
    for j in range(1, 5):
        out = [arb(0) for _ in range(len(w) + 2)]
        for k, a in enumerate(w):
            out[k] += a
            out[k + 1] -= 2 * (j * step).cos() * a
            out[k + 2] += a
        w = out
    norm = max(abs(c) for c in w)
    return step, [c / norm for c in w]


def entropy(p):
    if not (p > 0 and p < 1):
        raise ValueError("refine the interval")
    return -p * p.log() - (1 - p) * (1 - p).log()


def integral(coeff, start, n):
    step, weights = stencil()
    width = arb(1) / 100
    dx = width / n
    out = arb(0)
    # Composite midpoint with an interval bound on the second derivative.
    for j, w in enumerate(weights):
        lo = start + j * step
        for c in coeff:
            for k in range(n):
                mid = lo + (k + arb(1) / 2) * dx
                region = mid + arb(0, dx / 2)
                p = probability(c, region)
                if not (p > 0 and p < 1):
                    raise ValueError("refine the interval")
                amp = abs(c[1]) + abs(c[2])
                dp = 2 * p.sqrt() * amp
                ddp = 2 * amp * (amp + p.sqrt())
                sup = abs(((1 - p) / p).log()) * ddp + dp**2 / (p * (1 - p))
                out += (
                    w * dx * (entropy(probability(c, mid)) + arb(0, sup * dx**2 / 24))
                )
    return out


def witness(coeff, start):
    for n in (1, 4, 16, 64, 256, 1024):
        try:
            bound = integral(coeff, start, n)
        except ValueError:
            continue
        if bound.is_finite() and abs(bound) > 8 * bound.rad():
            break
    else:
        raise ArithmeticError("zero is not resolved well enough")
    step, w = stencil()
    width = arb(1) / 100
    last = start + step * 11 + width
    floor = (2 / arb.pi()).sqrt() * (-(last**2) / 2).exp()
    scale = width * sum(abs(z) for z in w) / 2

    def text(z):
        return z.str(11)

    return dict(
        start=text(start),
        pieces=n,
        density_floor=text(floor),
        slope=text(bound),
        tv_rate=text(scale),
        per_tv=text(bound / scale),
    )


def run(base):
    info, tape, signs = record(base)
    with ctx.workprec(160):
        x, c = coefficients(info, tape)
        chance = [probability(z, x) for z in c]
        # Compute the nominal pair probabilities directly on the observed settings.
        obs = pair.design(info, tape)
        actual = (tape["lo"][: len(obs[1])] - tape["hi"][: len(obs[1])]) / pair.ROOT
        reference = pair.direct(
            info, obs[0], obs[1], np.stack([actual, actual]) * pair.ROOT
        )
        for i, (home, p) in enumerate(zip((0, 64), chance, strict=True)):
            if abs(p - arb(float(reference[0, 0, 1, home]))) > arb("1e-10"):
                raise ArithmeticError("inconsistent hand response")
        return dict(
            key=generate.KEYS[0],
            write=2,
            homes=[0, 64],
            edge=4,
            observed=signs[1, [0, 64]].tolist(),
            x=x.str(15),
            probabilities=[z.str(15) for z in chance],
            fixed=witness(c, arb(8) / 100),
            centred=witness(c, x - 4 * arb(3) / 10 - arb(1) / 200),
        )


if __name__ == "__main__":
    import argparse
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    result = run(parser.parse_args().base)
    print(result)
    (generate.HERE / "interval.json").write_text(json.dumps(result, indent=1) + "\n")
