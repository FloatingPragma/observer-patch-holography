"""Enclose home 13's tick rate at a specified occurrence of its face.

Race the face against six directed transfer attempts. Keep a lower
bound for every placement including absorption. Charge all missing
probability to the worst outcome, including the uncomputed tail.
"""

from fractions import Fraction as F
import json
from math import comb, factorial, isqrt

from . import face_trial, flight, outside

SCALE = 10**20


def floor(x):
    return int(SCALE * x)


def exponential(x, n):
    return sum((-x) ** k / factorial(k) for k in range(n + 1))


def rates():
    root = F(isqrt(5 * SCALE**2), SCALE)
    p = (
        exponential((3 - root) / 32, 11),
        exponential((3 - root - 1 / F(SCALE)) / 32, 12),
    )
    z = (exponential(F(1, 32), 11), exponential(F(1, 32), 12))
    # Ratio of the six directed attempts to the offer of one particular face.
    ratio = [F(48 * 6, 600) * a * a * b for a, b in zip(p, z, strict=True)]
    return p, z, floor(1 / (1 + ratio[1])), floor(ratio[0] / (1 + ratio[0]))


def enclose(name, cap):
    p, z, offer, move = rates()
    r, s = (SCALE, 0) if name == "duet_shared" else (floor(z[0]), floor(1 - z[1]))
    pairs = outside.PAIRS
    positions = {pair: i for i, pair in enumerate(pairs)}
    directions = [d for edge in outside.links() for d in (edge, edge[::-1])]
    routes = []
    for i, pair in enumerate(pairs):
        targets = []
        for start, end in directions:
            if start in pair and end not in pair:
                other = pair[1 - pair.index(start)]
                targets.append(positions[tuple(sorted((other, end)))])
        assert len(targets) in (4, 6)
        routes.append(targets)
    incident = [i for i, pair in enumerate(pairs) if 13 in pair]
    answer = {}
    for arm in face_trial.ARMS:
        a = F(cap)
        probs = (
            {"spokes": F(1, 10)}
            if arm == "spokes"
            else {"caps": a / 10, "ring": (1 - a) / 10}
        )
        live = [
            floor(probs.get(face_trial.group(pair), 0)) if len(row) == 4 else 0
            for pair, row in zip(pairs, routes, strict=True)
        ]
        dead = 0
        counts = {1: [0, 0, 0], 20: [0, 0, 0]}
        for m in range(120):
            for n, row in counts.items():
                weight = comb(m + n - 1, m) * offer**n * move**m // SCALE ** (m + n - 1)
                row[0] += weight * sum(live)
                row[1] += weight * sum(live[i] for i in incident)
                row[2] += weight * dead
            # The live move matrix is symmetric. Each adjacent pair
            # has two possible reunions, including their failed attempts.
            following = []
            for i, targets in enumerate(routes):
                mass = sum(live[t] for t in targets) * SCALE
                if len(targets) == 4:
                    dead += 2 * r * live[i] // (6 * SCALE)
                    mass += 2 * s * live[i]
                following.append(mass // (6 * SCALE))
            live = following
        for n, (seen, held, ended) in counts.items():
            missing = SCALE**2 - seen - ended
            assert 0 <= missing * 10**13 < SCALE**2 and 0 <= held <= seen
            least = F(held, seen + missing)
            most = F(held + missing, seen + missing)
            lo = p[0] * (1 - (1 - z[0]) * most)
            hi = p[1] * (1 - (1 - z[1]) * least)
            assert hi - lo < F(1, 10**11)
            # Round outwards to eleven decimal places.
            answer[arm, n] = [
                float(int(lo * 10**11) / 10**11),
                float((1 + int(hi * 10**11)) / 10**11),
            ]
    return {str(n): [answer[arm, n] for arm in face_trial.ARMS] for n in (1, 20)}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    print(
        json.dumps(
            {law: enclose(law, face_trial.schedule(law)[0]) for law in flight.LAWS}
        )
    )
