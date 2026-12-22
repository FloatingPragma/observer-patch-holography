"""Exact orbital information retained by a posted sequence of sharp signs."""

from fractions import Fraction as Q


def exact_tape(edges):
    # A site coefficient is (u+i sqrt(3) v)/sqrt(3).
    amplitudes = {
        0: (Q(1), Q(0)),
        5: (Q(-1, 2), Q(-1, 2)),
        1: (Q(-1, 2), Q(1, 2)),
        7: (Q(0), Q(0)),
    }
    values = []
    for edge in (None, *edges):
        if edge is not None:
            a, b = edge
            u, v = amplitudes[a]
            x, y = amplitudes[b]
            amplitudes[a] = amplitudes[b] = ((u + x) / 2, (v + y) / 2)
        uu = sum(u * u for u, _ in amplitudes.values())
        vv = sum(v * v for _, v in amplitudes.values())
        uv = sum(u * v for u, v in amplitudes.values())
        probability = (uu + 3 * vv) / 3
        distance_squared = Q(4, 3) * (uu * vv - uv**2)
        values.append((probability, distance_squared))
    return values


def verify():
    boundary = [(0, 7), (1, 7), (0, 5), (5, 1), (1, 0)]
    inside = boundary[2:] + boundary[:2]
    result = exact_tape(boundary * 3)
    assert [v for _, v in result[:4]] == [1, Q(2, 3), Q(1, 6), 0]
    assert all(v == 0 for _, v in result[3:])
    assert all(v == 0 for _, v in exact_tape(inside * 3)[1:])
    return result


if __name__ == "__main__":
    print(
        "Exact all-word joint distinguishability squared:",
        [str(v) for _, v in verify()[:4]],
    )
