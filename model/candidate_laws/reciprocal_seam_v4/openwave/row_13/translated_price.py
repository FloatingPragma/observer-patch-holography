"""Energy-matched terminal signs for the touching three-charge release."""

from functools import cache
from itertools import product
import json
from pathlib import Path

from flint import acb, arb, ctx

from . import fringe_gap, translated_three as launch

OUT = Path(__file__).with_suffix(".json")
STOP = 91
PANELS = {
    "same": ((220, 221, 222), (230, 229, 228)),
    "clear": ((217, 216, 218), (226, 225, 224)),
    "short": ((220, 221, 222), (229, 228, 227)),
}


def flight(schedule):
    """Backward causal cone cuts only branches that cannot reach a detector."""
    lo, hi = 216, 230
    cone = [(lo, hi)]
    for i in reversed(range(STOP)):
        lo -= int(schedule[lo - 1] == i % 7)
        hi += int(schedule[hi] == i % 7)
        cone.append((lo, hi))

    @cache
    def phase(price):
        return acb(0, -arb(price) / 108).exp()

    step = cache(fringe_gap.step)
    z = {launch.START: acb(1)}
    lo, hi = min(launch.START), max(launch.START)
    for i in range(STOP):
        a, b = cone[STOP - i]
        for k in range(max(a, lo) - 1, min(b, hi) + 1):
            if schedule[k] != i % 7:
                continue
            # Disjoint links. Update each nontrivial two-word orbit once.
            for word in list(z):
                if k not in word and k + 1 not in word:
                    continue
                other = tuple(2 * k + 1 - x if k <= x <= k + 1 else x for x in word)
                if other < word and other in z:
                    continue
                u, v = z[word], z.get(other, 0)
                p, q, r, s = step(launch.price(other) - launch.price(word))
                z[word], z[other] = p * u + q * v, r * u + s * v
        a, b = cone[STOP - i - 1]
        z = {
            word: amp * phase(launch.price(word))
            for word, amp in z.items()
            if min(word) >= a and max(word) <= b
        }
        lo -= int(schedule[lo - 1] == i % 7)
        hi += int(schedule[hi] == i % 7)
    assert (lo, hi) == (197, 243)
    return z


def panel(z, left, right):
    a = [z[v] for v in product(*zip(left, right, strict=True))]
    probs = [abs(x) ** 2 for x in a]
    delta = [launch.price(x) - launch.price(launch.START) for x in (left, right)]
    sharp = (probs[0] + probs[-1]) / 2
    if delta[0] == delta[1]:
        sharp = abs(a[0] - a[-1]) ** 2 / 2
    return dict(
        words=[left, right],
        cost=delta,
        placements=[launch.rounded(p) for p in probs],
        minus=launch.rounded(sharp),
        eight=launch.rounded(sum(probs)),
        witness=launch.rounded(2 * sharp - sum(probs)),
        dephased_witness=launch.rounded(-sum(probs[1:-1])),
    )


def receipt():
    holders, schedule, manifest = launch.work_order.chart()
    assert [k for k in range(4, 449) if schedule[k] == 6] == [45]
    with ctx.workdps(65):
        z = flight(schedule)
        return dict(
            manifest=manifest,
            holders_216_to_230=holders[216:231],
            scale=launch.SCALE,
            stop=STOP,
            launch_rungs=launch.price(launch.START),
            touching_at_zero=[
                launch.rounded(abs(z[x]) ** 2)
                for x in (
                    (220, 221, 222),
                    (221, 220, 222),
                    (229, 230, 228),
                    (230, 229, 228),
                )
            ],
            panels={name: panel(z, *ends) for name, ends in PANELS.items()},
        )


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
