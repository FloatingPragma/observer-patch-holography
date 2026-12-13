"""Measure moments on actual four-address words, without the relative matrix."""

import json
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).parent


def certificate():
    expected = json.loads((HERE / "quartet.json").read_text())
    coeff = json.loads((HERE / "profile.json").read_text())
    width = 64
    # A translated four-site pattern, with at most sixteen vacancies inside.
    launch = {}
    for (i, j, k), (x, y) in zip(combinations(range(1, 20), 3), coeff, strict=True):
        for b in range(153, 280):
            a = complex(x, y) * 1j ** (b % 4) * (width - abs(b - 216))
            launch[b, b + i, b + j, b + k] = a
    mass = sum(int(a.real) ** 2 + int(a.imag) ** 2 for a in launch.values())
    short = 0
    arrival = defaultdict(lambda: [0, 0])
    num = 0
    gain = 355 * 108
    denominator = 452 * 108
    pairs = 0
    # Work in integers after the exact binary representation of the packet.
    for s, a in launch.items():
        x, y = int(a.real), int(a.imag)
        split = [v + (64 if v % 2 == 0 else -64) for v in s]
        if max(split) - min(split) < 96:
            short += x * x + y * y
        f = 0
        price = 0
        for pos, q, next_pos in zip(s, (1, -3, 1), s[1:]):
            f += q
            price += f * f * (next_pos - pos)
        assert f == -1
        price -= 6
        deg = 0
        for j, pos in enumerate(s):
            for dest in (pos - 1, pos + 1):
                if dest in s:
                    continue
                assert 0 <= dest < 456
                other = s[:j] + (dest,) + s[j + 1 :]
                target = arrival[other]
                target[0] -= gain * x
                target[1] -= gain * y
                deg += 1
                pairs += 1
                # i[H,X]_{other,s}, X the mean of the four positions.
                z = launch.get(other, 0j)
                num += gain * (dest - pos) * (int(z.imag) * x - int(z.real) * y)
        diag = gain * deg + price * 452
        arrival[s][0] += diag * x
        arrival[s][1] += diag * y
    moment = sum(
        x * int(launch.get(s, 0j).real) + y * int(launch.get(s, 0j).imag)
        for s, (x, y) in arrival.items()
    )
    second = sum(x * x + y * y for x, y in arrival.values())
    e = Fraction(moment, denominator * mass)
    var = Fraction(second, denominator**2 * mass) - e * e
    speed = Fraction(num, 4 * denominator * mass)
    assert (str(e), str(var), str(speed)) == tuple(
        expected[k] for k in ("energy", "variance", "speed")
    )
    assert str(Fraction(short, mass)) == expected["whole_control_64"]
    eps = Fraction(1, 10**7)
    assert e < Fraction(4431, 10000)
    assert var < (Fraction(1835, 100000) - 16 * eps) ** 2
    assert speed > Fraction(33, 100) + 2 * eps
    return len(launch), len(arrival), pairs


if __name__ == "__main__":
    print(certificate())
