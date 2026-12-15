"""Check the five station timings with signed feedback, then two metric controls."""

from fractions import Fraction as Q
from itertools import combinations, permutations, product
import json
from math import cos, pi, sqrt

import numpy as np

from . import port_clocks as s


def test_ports_and_mirrors():
    saved = json.loads(s.OUT.read_bytes())
    assert saved == json.loads(json.dumps(s.report(), default=str))
    base = json.loads(s.f.OUT.read_bytes())["ports"]
    more = json.loads(s.a.OUT.read_bytes())["extra_ports"]
    bank, d, lap = s.chart(s.f.cached(base | more | saved["extra_ports"]))
    taps = s.fronts(bank, d, lap)
    d = d.astype(float)

    def echo(i, mirrors, start=0):
        # Independent update of flux and potential. Read from local launch.
        q = np.zeros_like(d)
        p = np.zeros_like(d)
        out = []
        for step in range(8 + start):
            if step == start:
                p += bank[i]
            p -= lap @ q / 3
            q += d * p
            for j, sign in mirrors:
                p += sign * (bank[j] @ q) * bank[j]
            out.append(bank[i] @ q)
        return np.array(out[start:])

    def leading(y, t, goal):
        assert np.max(abs(y[: t - 1])) < 5e-13
        assert abs(y[t - 1] - float(goal)) < 5e-13

    eps = Q(1, 10**7)
    for i, j in permutations(range(5), 2):
        t = 2 if (i - j) % 5 in (1, 4) else 3
        edge = saved["returns"]["".join(map(str, sorted((i, j))))]
        assert edge["odd_even_writes"] == [2 * t, 2 * t + 1]
        assert (Q(edge["det"]) == 0) == ({i, j} in ({1, 2}, {1, 3}))
        for x, y in product(range(3 * i, 3 * i + 3), range(3 * j, 3 * j + 3)):
            assert not taps[: t - 1, x, y].any()
            k = taps[t - 1, x, y]
            # Opposite mirror settings on repetitions with different time zeros.
            pos, neg = echo(x, [(y, 1)]), echo(x, [(y, -1)], 3)
            odd = (pos - neg) / 2
            even = (pos + neg) / 2 - echo(x, [])
            leading(odd, 2 * t, k * k)
            leading(even, 2 * t + 1, k * k * taps[0, y, y])
            if x % 3 < 2 and y % 3 < 2:
                assert min(k * k, k * k * taps[0, y, y]) > eps
            if x == 5 and y in (6, 9):
                late = Q(5, 1458) if y == 6 else Q(239, 419904)
                leading(odd, 2 * t + 2, late * late)
        # Any two actual ports per end retain at least one resolved channel.
        for a, b in product(combinations(range(3), 2), repeat=2):
            assert (
                max(
                    taps[t - 1, 3 * i + x, 3 * j + y] ** 2
                    * taps[0, 3 * j + y, 3 * j + y]
                    for x, y in product(a, b)
                )
                > eps
            )
    mixed = (
        sum(z * w * echo(3, [(6, z), (9, w)]) for z, w in product((-1, 1), repeat=2))
        / 4
    )
    leading(mixed, 7, Q(1, 1062882))


def test_fixed_delays_and_geometry():
    # The common leg correction restores a plane only with changed self delay.
    shift = (3 - sqrt(5)) / 2
    edge, diagonal = 2 - shift, 3 - shift
    assert abs(diagonal / edge - (1 + sqrt(5)) / 2) < 1e-14
    assert abs((2 * edge + diagonal) + 3 * shift - 7) < 1e-14
    assert (1 - shift) + shift == 1 and 1 + shift > 1
    lengths = np.array(
        [
            [0 if i == j else 2 if (i - j) % 5 in (1, 4) else 3 for j in range(5)]
            for i in range(5)
        ]
    )
    centre = np.eye(5) - 1 / 5
    eig = np.linalg.eigvalsh(-centre @ (lengths**2) @ centre / 2)
    assert abs(eig[0]) < 1e-12 and eig[1] > 0.45 > 2 * (6 * 0.03 + 0.03**2)
    for frame in range(5):
        twice = lengths[frame] ** 2
        gram = (twice[:, None] + twice[None, :] - lengths**2) / 2
        assert np.linalg.matrix_rank(gram) == 4
    # Unit vector Gram for a round three-sphere at inverse radius z.
    c, b = cos(2 * pi / 5), cos(4 * pi / 5)

    def row(z):
        return 1 + 2 * cos(2 * z) + 2 * cos(3 * z)

    assert row(0.73) > 0 > row(0.74)
    for u, v in ((c, b), (b, c)):
        assert (
            1
            + 2 * min(u * cos(2 * z) for z in (0.73, 0.74))
            + 2 * min(v * cos(3 * z) for z in (0.73, 0.74))
            > 0.44
        )
