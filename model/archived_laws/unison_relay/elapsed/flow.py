"""Test transferable clock offsets on earlier, fully settled Relay deliveries.

Only closing words enter the two geometric inequalities. Contact and sign
tapes separately audit the motion, first read and termination. See FLOW.md.
"""

from collections import Counter
import json

import numpy as np
from flint import arb, ctx

from ...unison_reply import front, packet
from ..belt import interval_runs, mail_runs
from ..strings import random_runs, validation_runs
from ..watch import patch
from ..watch.ratio import bounds


# Each row contains (from, to, archive ID, load, starting close).
# Archive IDs are lookup keys only. Neither leg costs nor paths use them.
OPPOSITE = ((4, 14, 202612260, 2, 3), (14, 4, 202612330, 2, 1))
# Additional entries are the integer multiplicity and direction coefficients.
RELEASE = (
    (1, 11, 94, 0, 165, 1, (1, 1, 0)),
    (11, 9, 97, 2, 164, 1, (-3, -5, 4)),
    (9, 4, 107, 2, 173, 2, (-4, 7, -3)),
    (4, 10, 100, 2, 174, 2, (7, 0, -3)),
    (10, 17, 72, 2, 172, 1, (-6, 5, 5)),
    (17, 1, 119, 2, 168, 1, (0, -1, -1)),
    (10, 9, 95, 2, 165, 1, (-1, -1, 1)),
)
FRAME = (0, 1, 5)
SELECTED = set(OPPOSITE) | {r[:5] for r in RELEASE}


def track(info, lab, signs, p):
    """Trace the hand at the first stated close back to its origin, then to first read."""
    a, b, key, q, k = p[:5]
    words = front._words(info)
    trail = []
    tag = np.arange(20)
    for n, row in enumerate(lab, 1):
        where = tag.copy()
        moves = []
        for i, j in front._contacts(row):
            w = int(words[n - 1, i, row[i].tolist().index(j)])
            if w // 27 != w // 3 % 3:
                if n == k + 1:
                    moves.extend(
                        [(int(tag[i]), int(i), int(j)), (int(tag[j]), int(j), int(i))]
                    )
                tag[i], tag[j] = tag[j], tag[i]
        trail.append(tag.copy())
        if n == k:
            origin = int(tag[a])
        if n == k + 1:
            if tag[b] != origin or where[a] != origin:
                raise ValueError("changed hand")
            route = [a]
            for hand, start, end in moves:
                if hand == origin:
                    if route[-1] != start:
                        raise ValueError("discontinuous path")
                    route.append(end)
            if route[-1] != b:
                raise ValueError("wrong station")

    if info["initial_loads"][origin] != q:
        raise ValueError("wrong birth load")
    for n, row in enumerate(trail, 1):
        station = int(np.flatnonzero(row == origin).item())
        slots = words[n - 1, station]
        end = int(slots[-1] // 3 % 3)
        read = end == 1 and bool(np.any(slots // 27 != slots // 3 % 3))
        sign = int(signs[n - 1, station])
        if read != bool(sign):
            raise ValueError("detector")
        if read:
            if n <= k + 1:
                raise ValueError("reset before arrival")
            return dict(
                key=key,
                load=q,
                close=k,
                origin=origin,
                route=route,
                deadline_codes=[int(words[k - 1, a, -1]), int(words[k, b, -1])],
                first_read=dict(write=n, home=station, sign=sign),
                settled=len(words),
            )
        if end != q:
            raise ValueError("lost carrier")
    raise ValueError("no later detector")


def inventory(faces, gram):
    legs = {}
    receipts = {}
    singles = []
    moves = Counter()
    for name, module, release in (
        ("random", random_runs, 1),
        ("validation", validation_runs, 1),
        ("mail", mail_runs, 164),
        ("interval", interval_runs, 164),
    ):
        if release > 1 and module.END != release:
            raise ValueError("release")
        total = writes = 0
        for label, (info, tape, signs) in module.load():
            key = int(label)
            total += 1
            writes += len(signs)
            if info["faces"] != faces:
                raise ValueError("chart mismatch")
            if len(signs) <= release:
                continue
            closing = front._words(info)[:, :, -1] // 3 % 3
            for k in range(release, len(closing)):
                for q in (2,) if release == 1 else (0, 2):
                    start = np.flatnonzero(closing[k - 1] == q)
                    end = np.flatnonzero(closing[k] == q)
                    if len(start) != 1 or len(end) != 1 or start[0] == end[0]:
                        continue
                    a, b = int(start[0]), int(end[0])
                    p = (a, b, key, q, k)
                    moves[name] += 1
                    if release == 1 and gram[np.ix_(faces[a], faces[b])].max() < 0:
                        singles.append(p)
                    if p in SELECTED:
                        legs[key] = track(info, tape["lab"], signs, p)
        receipts[name] = dict(
            receipt=packet.digest(module.BOOK),
            data=packet.digest(module.DATA),
            histories=total,
            writes=writes,
            moves=moves[name],
        )
    if len(legs) != len(OPPOSITE) + len(RELEASE):
        raise ValueError("missing move")
    if sum(r["histories"] for r in receipts.values()) != 288:
        raise ValueError("missing data")
    return dict(panels=receipts, opposite_moves=singles, legs=list(legs.values()))


def geometry(faces, gram, seams, cycle=RELEASE):
    """Enclose directions directly from the measured Gram matrix."""
    err = arb("1e-12")

    def G(i, j):
        return arb(float(gram[i, j]), err)

    def dot(i, v):
        return sum(u * G(i, j) for u, j in zip(v, FRAME, strict=True))

    def cos(x, y):
        def product(a, b):
            return sum(G(i, j) for i in a for j in b)

        return product(x, y) / (product(x, x) * product(y, y)).sqrt()

    deg = 180 / arb.pi()
    beta = cos(seams[0], seams[10]).acos()
    gamma = cos(seams[0], seams[7]).acos()
    if not gamma < beta:
        raise ValueError("misordered radar")
    raw = gram[np.ix_(faces[4], faces[14])]
    largest = max(map(float, raw.flatten()))
    alpha = (arb(largest) + err).acos()
    if not beta - gamma < alpha < beta:
        raise ValueError("opposite placement")
    common = 2 * alpha / (beta - gamma)
    radial = dict(
        corners=[faces[4], faces[14]],
        block=raw.tolist(),
        angle_lower=bounds(alpha * deg)[0],
        triangle_margin_degrees=bounds((alpha - beta + gamma) * deg)[0],
        prompt_lower=bounds(4 * alpha / beta)[0],
        common_lower=bounds(common)[0],
        offset_difference_lower=bounds(common - 2)[0],
        differential_latency_lower=bounds(1 - 2 / common)[0],
    )

    net = Counter()
    values = {}
    mass = 0
    independent = []
    for a, b, _, _, _, w, u in cycle:
        if w <= 0:
            raise ValueError("nonpositive weight")
        net[a] += w
        net[b] -= w
        mass += w
        norm = sum(z * dot(j, u) for j, z in zip(FRAME, u, strict=True)).sqrt()
        if not norm > 0:
            raise ValueError("null direction")
        for home, sgn in ((a, 1), (b, -1)):
            row = values.setdefault(home, [arb(0) for _ in range(3)])
            for slot, j in enumerate(faces[home]):
                row[slot] += sgn * w * dot(j, u) / norm
        # Control permitting each endpoint to take a different location per leg.
        best = max(float(gram[i, j]) for i in faces[a] for j in faces[b])
        independent.append((arb(best) - err).acos() * deg)
    if any(net.values()):
        raise ValueError("unbalanced offsets")
    low = {str(a): min(bounds(v)[0] for v in row) for a, row in values.items()}
    if not min(low.values()) > 0:
        raise ValueError("negative support")
    chord = sum(arb(z) for z in low.values()) / mass
    x = arb(27) / 20
    slope = 1 / (1 - (x / 2) ** 2).sqrt()
    angle = 2 * (x / 2).asin()
    ceiling = angle + slope * (2 - x)
    if not (chord > x and ceiling < beta):
        raise ValueError("invalid tangent")
    lower = angle + slope * (chord - x)
    mean = lower / (beta - gamma)
    if not (mean > 1 and all(z < 71 for z in independent)):
        raise ValueError("unresolved")
    return dict(
        tolerance="1e-12",
        beta=bounds(beta * deg),
        gamma=bounds(gamma * deg),
        opposite=radial,
        release=dict(
            edges=cycle,
            mass=mass,
            home_minima=low,
            chord_lower=bounds(chord)[0],
            tangent_max=bounds(ceiling * deg)[1],
            mean_capped_angle_lower=bounds(lower * deg)[0],
            mean_periods_lower=bounds(mean)[0],
            differential_latency_lower=bounds(1 - 1 / mean)[0],
            independent_corner_upper=max(bounds(z)[1] for z in independent),
        ),
    )


def report():
    source, faces, seams, gram = patch.read()
    with ctx.workprec(128):
        patch.check(gram, faces, seams)
        result = geometry(faces, gram, seams)
    return dict(
        calibration={
            k: source[k]
            for k in ("chart", "bearing_receipt", "bearing_archive", "launches")
        },
        **inventory(faces, gram),
        bounds=result,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
