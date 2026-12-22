"""Outward bounds for every nonidle local five-booking word, using interval quaternions."""

from math import ceil, floor
import mpmath as mp
from model.candidate_laws.mamenas_visser import candidate as mv


def cross(u, v):
    return [
        u[(i + 1) % 3] * v[(i + 2) % 3] - u[(i + 2) % 3] * v[(i + 1) % 3]
        for i in range(3)
    ]


def qproduct(left, right):
    a, u = left
    b, v = right
    return a * b - sum(x * y for x, y in zip(u, v)), [
        a * y + b * x + z for x, y, z in zip(u, v, cross(u, v))
    ]


def certified_span(incident, commutator=True):
    iv = mp.iv
    previous = iv.dps
    iv.dps = 45
    try:
        a = (1 + iv.sqrt(5)) / 2
        raw = mv.port_vectors()[0]
        matrices = []
        for gold in (a, 1 - a):
            frame = [
                [
                    iv.mpf(int(x)) if abs(x) <= 1 else (gold if x > 0 else -gold)
                    for x in row
                ]
                for row in raw
            ]
            bank = []
            for p, q in mv.LABELLING:
                v, w = frame[p], frame[q]
                # At s=sqrt(2) the native exponent is -theta times the hat of this vector.
                b = [
                    iv.sqrt(2) * (x + y) / 4 + (z / 4 if commutator else 0)
                    for x, y, z in zip(v, w, cross(v, w))
                ]
                norm = iv.sqrt(sum(x * x for x in b))
                h = iv.pi * norm / 10
                bank.append((iv.cos(h), [-iv.sin(h) * x / norm for x in b]))
            matrices.append(bank)
        principal = []
        continuous = []
        for bank in matrices:
            for edges in incident:
                for mask in range(1, 32):
                    quat = (iv.mpf(1), [iv.mpf(0)] * 3)
                    for j, index in enumerate(edges):
                        if mask & (1 << j):
                            quat = qproduct(bank[index], quat)
                    scalar, vector = quat
                    g = 2 * iv.atan2(iv.sqrt(sum(x * x for x in vector)), abs(scalar))
                    for value in (g, 2 * g):
                        continuous.append(value)
                        other = 2 * iv.pi - value
                        principal.append(
                            iv.mpf([min(value.a, other.a), min(value.b, other.b)])
                        )
        report = {}
        for label, rates in (
            ("tracked_double_angle", continuous),
            ("whole_cycle_principal", principal),
        ):
            lower = min(rate.a for rate in rates)
            upper = max(rate.b for rate in rates)
            # Two extra last-display units cover enclosure-to-float conversion before outward rounding.
            scale = 10**7
            report[label] = {
                "nonidle_addressed_transitions": len(rates),
                "positive_rate_lower": (floor(float(lower) * scale) - 2) / scale,
                "all_rate_upper": (ceil(float(upper) * scale) + 2) / scale,
                "span_upper": (ceil(float((upper / lower).b) * scale) + 2) / scale,
            }
        return report
    finally:
        iv.dps = previous
