"""Ball-arithmetic witness on a published Spindle crossing, independent of the large panels."""

from itertools import product

import numpy as np
from flint import acb, acb_mat, arb, arb_mat, ctx

from ...unison_loom import exchange_calibration as ec
from .. import charged_flight, rank, split_clock

KEY = "L2-7093"
HOMES = (198, 204)
WRITE = 3
BITS = tuple(product((0, 1), repeat=4))


def settings(info, tape, signs, homes, write):
    """Reconstruct two directions from the exact binary inputs in the archive."""
    grid = split_clock.reader.layout(info)
    words = split_clock.clock.sphere._codes(info).reshape(grid.n, -1, 3).astype(int)
    tickets = split_clock.tickets(info, signs)
    ends = tickets[tickets["write"] == write]
    if not all(
        ((ends["end"] == i) & (ends["origin"] == j)).sum() == 1
        for i, j in zip(homes, homes[::-1], strict=True)
    ):
        raise ValueError("not a reciprocal crossing")
    identity = acb_mat(np.eye(5, dtype=int).tolist())
    source = acb_mat(5, 5)
    n = rank.direction(1, 1)
    fixed, free = acb_mat(5, 5), acb_mat(5, 5)
    for i in range(5):
        source[i, i] = acb(0, 1) / 3 if i < 3 else -acb(0, 1) / 2
    for i, j in product(range(3), repeat=2):
        fixed[i, j] = n[i] * n[j]
        free[i, j] = int(i == j) - fixed[i, j]
    proj = (fixed, free)
    field = [acb_mat(5, 5) for _ in grid.port]
    links = [
        rank.gate(p, tape["lo"][0, e], tape["hi"][0, e])
        for e, p in enumerate(grid.port)
    ]
    for t in range(write - 1):
        c = words[grid.pair[:, 0], t, grid.slot[:, 0]]
        ec.advance(grid, links, field, c // 3 % 3 - c // 27, identity, source)
    edge = {tuple(pair): e for e, pair in enumerate(grid.pair)}

    def pulses(h, others):
        op = identity
        for other in others:
            e = edge[min(h, other), max(h, other)]
            pulse = rank.gate(
                grid.port[e], tape["lo"][write - 1, e], tape["hi"][write - 1, e]
            )
            op = (pulse if h < other else ec.rank.adj(pulse)) * op
        return op

    out = []
    for i, j in zip(homes, homes[::-1], strict=True):
        before, after = info["partners"][i], info["partners"][j]
        u = pulses(i, before[: before.index(j) + 1])
        v = pulses(j, after[after.index(i) + 1 :])
        m = links[edge[homes]]
        if i > j:
            m = ec.rank.adj(m)
        low = [
            (proj[c] * v * proj[d] * m * proj[b] * u * proj[a])[0, 0] / 2
            for a, b, d, c in BITS
        ]
        out.append((low, (v * m * u)[3, 3] / 2))
    return out


def evaluate(arms, angles):
    turn = arb.pi() / 6
    high = (acb(0, -1) * turn * (3 + arb(5).sqrt()) / 2).exp()
    z = [
        (acb(0, -1) * sum(t * i for t, i in zip(angles, bits, strict=True))).exp()
        for bits in BITS
    ]
    readings, jacobian = [], []
    for coeff, e in arms:
        pieces = [a * b for a, b in zip(coeff, z, strict=True)]
        first = sum(pieces)
        value = first + high * e
        other = first - acb(0, 1) * high * e
        readings.append([abs(value) ** 2, abs(other) ** 2])
        row = []
        for i, j in ((0, 3), (1, 2)):
            slope = sum(
                x * acb(0, bits[j] - bits[i])
                for x, bits in zip(pieces, BITS, strict=True)
            )
            row.append(2 * (value.conjugate() * slope).real)
        jacobian.append(row)
    return arb_mat(readings), arb_mat(jacobian)


def slope_bound(arms, reference, weights, floor, target):
    """Interpolate the divided difference along the rays of the simplex."""
    m, n = 24, 10
    t = arb.pi() / 6
    high = (acb(0, -1) * t * (3 + arb(5).sqrt()) / 2).exp()

    def origin(u):
        ans = arb(0)
        for (even, odd), (coeff, e) in zip(weights, arms, strict=True):
            low = slope = acb(0)
            for a, (i, j, k, l) in zip(coeff, BITS, strict=True):
                piece = a * (acb(0, -1) * t * i).exp()
                low += piece
                slope += piece * acb(0, 1) * (i - j * u[0] - k * u[1] - l * u[2])
            combo = (even + odd) * low + acb(even, -odd) * high * e
            ans += 2 * (combo.conjugate() * slope).real
        return ans

    # Check every angular node including the limiting derivative at zero.
    for i in range(m + 1):
        for j in range(m + 1 - i):
            u = (arb(i) / m, arb(j) / m, arb(m - i - j) / m)
            if not origin(u) > floor:
                raise ArithmeticError("uncertain initial slope")
            for index in range(1, n + 1):
                s = t * index / n
                value, _ = evaluate(arms, [t - s, s * u[0], s * u[1], s * u[2]])
                q = value - reference
                if (
                    not sum(
                        w * q[a, h]
                        for a, row in enumerate(weights)
                        for h, w in enumerate(row)
                    )
                    > floor * s
                ):
                    raise ArithmeticError("insufficient divided difference")
    # Interpolation bounds in IDENTIFICATION.md.
    scale = sum(abs(w) for row in weights for w in row)
    if not floor - scale * (8 * t**2 / (24 * n * n) + 9 * t / (8 * m * m)) > target:
        raise ArithmeticError("interpolation allowance")


def certify():
    with ctx.workprec(192):
        arms = settings(*charged_flight.delivery(KEY), HOMES, WRITE)
        b = arb.pi() / 12
        reference, _ = evaluate(arms, [2 * b, 0, 0, 0])

        def gap(x, y):
            q, j = evaluate(arms, [x, y, b - y, b - x])
            return q - reference, j

        x, y = arb("0.1490272706977"), arb("0.2282983019212")
        r = arb("0.00000001")
        fuzz = arb("0 +/- 1") * r
        centre, j = gap(x, y)
        box, d = gap(x + fuzz, y + fuzz)
        if not (x + fuzz > 0 and y + fuzz > 0 and x + fuzz < b and y + fuzz < b):
            raise ArithmeticError("outside domain")
        pre = j.inv()
        residual = pre * centre
        linear = arb_mat([[1, 0], [0, 1]]) - pre * d
        for i in (0, 1):
            if not (
                abs(residual[i, 0]) + r * (abs(linear[i, 0]) + abs(linear[i, 1])) < r
            ):
                raise ArithmeticError("failed inward bound")
        if not any(abs(box[i, 1]) > arb(1) / 100 for i in (0, 1)):
            raise ArithmeticError("no second detector gap")
        slope_bound(arms, reference, ((1, 1), (-1, -1)), arb(35) / 1000, arb(1) / 40)
        return [str(box[i, 1]) for i in (0, 1)]


def receiver(info, tape, signs):
    """The switched detector at odd home 29 uses the even basis."""
    with ctx.workprec(256):
        arms = settings(info, tape, signs, (29, 31), 21)
        ref, _ = evaluate(arms, [arb.pi() / 6, 0, 0, 0])
        slope_bound(arms, ref, ((0, 0), (-1, 0)), arb(1515) / 10000, arb(149) / 1000)
        if not (arb(121960) / 1000000 < ref[1, 0] < arb(121961) / 1000000):
            raise ArithmeticError("different reference")
        return str(ref[1, 0])


if __name__ == "__main__":
    print(certify())
