"""Averaged small-ball survey and an exact test with the terminal frequencies."""

from itertools import combinations, product
import json
from pathlib import Path
import sympy as s

from . import mirror_ranges as m

OUT = Path(__file__).with_suffix(".json")
R = s.Rational


def survey():
    """Allow independent changes in the six ray lengths, angles and three tides."""
    pairs = list(combinations(range(3), 2))
    k = s.symbols("k01 k02 k12")
    # Fractional spoke changes. Transverse direction changes can differ on
    # the two rays of an axis. The reference signs are carried by the other ray.
    dr = s.symbols("x:6")
    da = s.symbols("a:6_:3")
    cross = []
    for (i, j), tide in zip(pairs, k, strict=True):
        for a, b in product(range(2), repeat=2):
            u, v = i + 3 * a, j + 3 * b
            angle = (-1) ** a * da[3 * v + i] + (-1) ** b * da[3 * u + j]
            cross.append((dr[u] + dr[v] - angle) / 2 - tide / 12)
    x = sum((dr[i] + dr[i + 3]) / 2 for i in range(3)) / 3
    y = sum(cross) / 12
    mean = sum(k) / 3
    assert s.expand(y - x + mean / 12) == 0
    area = 2 * x - mean / 3
    volume = 3 * x - mean / 5
    assert s.expand(area - 2 * volume / 3 - 12 * (y - x) / 5) == 0
    return s.expand(y - x)


def report():
    data = m.report()
    first, second = data["balanced"], data["nearby"]
    p0, p1 = [R(d["p"]) for d in (first, second)]

    def obs(name):
        u, v = [R(d[name]) for d in (first, second)]
        return u, (v - u) / (p1 - p0)

    d0, dc = obs("ordinary_odd")
    r0, dr = obs("mirror_odd")
    assert r0 > d0 and dr < 0 < dc
    # A fixed log-linear ruler is given the most favourable reference ratio.
    # Display slopes in units of ln 2. Only the reference geometry is used.
    gain = 1 / (2 * (r0 - d0))
    x, y = gain * dr, gain * dc
    k = 12 * (x - y)
    full = 2 * x - k / 3
    volume = 3 * x - k / 5
    assert volume == 0 and full > 0
    return dict(
        holders=data["holders"],
        references=[str(p0), str(p1)],
        diameter_odd_slope=str(dr),
        cross_odd_slope=str(dc),
        mean_cross_minus_diameter=str(survey()),
        example_per_ln2={
            key: str(value)
            for key, value in dict(
                gain=gain,
                x=x,
                y=y,
                k=k,
                log_area=full,
                log_volume=volume,
                logical_entropy=3,
            ).items()
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
