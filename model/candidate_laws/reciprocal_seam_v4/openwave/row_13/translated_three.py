"""Unmonitored charge transfer to two intact, disjoint translates."""

from functools import cache
from itertools import product
import json
from pathlib import Path

from flint import acb, arb, ctx

from . import work_order

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**12
START = (220, 221, 222)
SHIFTS = (-3, 3)


@cache
def price(word):
    """Word entries are the positions of 1,2,5. Include all 445 electric cuts."""
    last, field, total = work_order.START, -3, 0
    for x, q in sorted(zip(word, (1, 1, -3), strict=True)):
        total += (x - last) * field**2
        field += q
        last = x
    return total + (work_order.END - last) * field**2


def fly(times, start):
    """Ball arithmetic with a separate amplitude for every occupied word."""
    g = arb.pi() / 4

    @cache
    def idle(n):
        return acb(0, -arb(n) / 108).exp()

    @cache
    def gate(delta):
        # The full electric phase at the input has already been applied.
        d = arb(delta) / 216
        w = (g * g + d * d).sqrt()
        f = acb(0, -g - d).exp()
        return f * acb(w.cos(), d * w.sin() / w), f * acb(0, g * w.sin() / w)

    z = {start: acb(1)}
    lo, hi = min(start), max(start)
    for n in range(49):
        z = {v: a * idle(price(v)) for v, a in z.items()}
        for k in range(lo - 1, hi + 1):
            if times[k] != n % 7:
                continue
            moved = {}
            for v, a in z.items():
                if k not in v and k + 1 not in v:
                    moved[v] = a
                    continue
                alt = tuple(2 * k + 1 - x if k <= x <= k + 1 else x for x in v)
                stay, hop = gate(price(alt) - price(v))
                moved[v] = moved.get(v, 0) + stay * a
                moved[alt] = moved.get(alt, 0) + hop * a
            z = moved
        lo -= int(times[lo - 1] == n % 7)
        hi += int(times[hi] == n % 7)
    assert (lo, hi) == (208, 231)
    assert all(lo <= min(v) and max(v) <= hi for v in z)
    assert abs(sum(abs(a) ** 2 for a in z.values()) - 1) < arb("1e-25")
    return z


def rounded(x):
    return int((x * SCALE + arb(1) / 2).floor().unique_fmpz())


def observe(times, start):
    z = fly(times, start)
    placements = [
        tuple(x + d for x, d in zip(start, s, strict=True))
        for s in product(SHIFTS, repeat=3)
    ]
    a = [z[v] for v in placements]
    prob = [abs(v) ** 2 for v in a]
    cross = a[0].conjugate() * a[-1]
    sign = (acb(-12, -5) * cross / 13).real
    both = prob[0] + prob[-1]
    mixed = sum(prob[1:-1])
    keep = arb(1) / arb(2).sqrt()
    assert [price(v) - price(start) for v in (placements[0], placements[-1])] == [
        21,
        -21,
    ]
    return dict(
        price_rungs=price(start),
        placements=[rounded(w) for w in prob],
        cross=[rounded(cross.real), rounded(cross.imag)],
        coherent=rounded(both / 2 + sign),
        three_level=rounded(both / 2 + sign * keep),
        dephased=rounded(both / 2),
        witness=rounded(2 * sign - mixed),
        three_level_witness=rounded(2 * sign * keep - mixed),
        two_level_ceiling=rounded(abs(cross) - mixed),
        eight=rounded(both + mixed),
    )


def receipt():
    holders, times, manifest = work_order.chart()
    assert [i for i in range(4, 449) if times[i] == 6] == [45]
    with ctx.workdps(65):
        return dict(
            manifest=manifest,
            holders_217_to_225=holders[217:226],
            scale=SCALE,
            CCL=observe(times, START),
            CLC=observe(times, (220, 222, 221)),
        )


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
