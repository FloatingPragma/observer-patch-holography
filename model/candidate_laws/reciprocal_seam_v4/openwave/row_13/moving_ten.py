"""A sliding ten-seat test, with integer weights and no state propagation."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
SOURCE = OUT.with_name("front_gap.json")


def route():
    data = json.loads(SOURCE.read_bytes())
    sites = data["holders"][1:]  # The companion has no active bridge.
    order = data["priorities"][1:]
    height = [0] * len(sites)
    phases = [0] * len(order)
    for i in sorted(range(len(order)), key=order.__getitem__):
        phases[i] = max(height[i : i + 2])
        height[i] = height[i + 1] = phases[i] + 1
    assert len(sites) == 456 and len(phases) == 455 and max(phases) == 6
    return sites, phases


def patterns(n):
    full = [tuple(range(i, i + 9)) for i in range(n - 8)]
    holes = [
        tuple(k for k in range(i, i + 10) if k != hole)
        for i in range(n - 9)
        for hole in range(i + 1, i + 9)
    ]
    return full + holes


def blocks(words, bonds):
    # Each key records occupancies of the active pairs and untouched singles.
    # The full block has two orientations for each singly occupied pair.
    groups = defaultdict(list)
    for j, slots in enumerate(words):
        key = tuple(x - 1 if x - 1 in bonds else x for x in slots)
        groups[key].append(j)
    for key, group in groups.items():
        mixed = tuple(x for x in key if x in bonds and key.count(x) == 1)
        yield mixed, tuple(group)


def eliminate(words, phases, rounds):
    """For each deletion record the earlier-round bounds it can use."""
    live = [set(range(len(words))) for _ in range(7)]
    tables = [
        list(blocks(words, {x for x, p in enumerate(phases) if p == i}))
        for i in range(7)
    ]
    trace, inventory = [], []
    for _ in range(rounds):
        nxt = [s.copy() for s in live]
        use = {}
        for i, table in enumerate(tables):
            j = (i + 1) % 7
            for mixed, group in table:
                left = live[i].intersection(group)
                right = live[j].intersection(group)
                both = left | right
                if not both:
                    continue
                if (
                    left
                    and right
                    and not any(len({x in words[a] for a in both}) == 1 for x in mixed)
                ):
                    continue
                # Twice the cost for this rule, with deterministic tie-breaks.
                cost = 7 if left and right else 2
                for side, current in enumerate([left, right]):
                    p = (i + side) % 7
                    nxt[p].difference_update(current)
                    rule = (
                        cost,
                        len(mixed),
                        side,
                        group,
                        tuple(sorted(left)),
                        tuple(sorted(right)),
                    )
                    for a in current:
                        key = (p, a)
                        use[key] = min(rule, use.get(key, rule))
        trace.append(use)
        live = nxt
        inventory.append(list(map(len, live)))
    return trace, inventory


def certificate(words, trace, first_phase=0, stops=range(1, 18)):
    """Prove 1 <= sum_t w_t Pr(wide at t), in integer units."""
    center = 9  # first_phase names the next matching at t=0, A=0.
    unit = 2 ** len(trace)
    pending = Counter({(center, a): unit for a in range(len(words))})
    outside = Counter()
    for use in reversed(trace):
        batch = Counter()
        for (t, a), weight in list(pending.items()):
            rule = use.get(((first_phase + t) % 7, a))
            if rule is None:
                continue
            del pending[t, a]
            group = (t - rule[2], rule)
            batch[group] = max(batch[group], weight)
        for (t, rule), weight in batch.items():
            cost, m, side, group, left, right = rule
            assert weight > 0 and weight % 2 == 0
            assert t in stops and t + 1 in stops
            for k, current in enumerate([left, right]):
                # Bound the deleted mass by the block mass less the
                # already excluded mass on this side.
                h = weight // 2 * (cost - 2 * int(side == k))
                if not h:
                    continue
                for a in group:
                    if a not in current:
                        pending[t + k, a] += h
                if len(group) < 2**m:
                    outside[t + k, k, group] += h
    assert not pending
    # At each stop, separately on each incident layer, the blocks partition
    # the wide probability. Different layers can group the same words differently.
    largest = Counter()
    for (t, k, _), weight in outside.items():
        largest[t, k] = max(largest[t, k], weight)
    total = Counter({center: unit})
    for (t, _), weight in largest.items():
        total[t] += weight
    assert set(total) <= set(stops)
    assert all((4 * h) % unit == 0 for h in total.values())
    return [4 * total[t] // unit for t in stops]


def dark_control():
    n = Fraction(2, 448)
    p = (4 - Fraction(6, 448)) / 447
    return {
        name: str(4 * w * (1 - w) * Fraction(443, 446))
        for name, w in [("N", n), ("P", p)]
    }


def report():
    sites, phases = route()
    compact = patterns(len(sites))
    trace, sizes = eliminate(compact, phases, 10)
    assert sizes[7][2] == 0 and not any(sizes[-1])
    weights = certificate(compact, trace[:8])
    all_phases = [certificate(compact, trace, i, range(20)) for i in range(7)]
    envelope = list(map(max, zip(*all_phases, strict=True)))
    return dict(
        source_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        first_last=[sites[0], sites[-1]],
        compact=len(compact),
        survivors=sizes,
        quarter_weights=weights,
        randomized_floor=str(Fraction(4, sum(weights))),
        time_average_floor=str(
            Fraction(4, 7 * max(sum(weights[i::7]) for i in range(7)))
        ),
        weights_by_next_matching=dict(zip("ABCDEFG", all_phases, strict=True)),
        known_phase_floor=str(Fraction(4, max(map(sum, all_phases)))),
        envelope_weights=envelope,
        envelope_floor=str(Fraction(4, sum(envelope))),
        uniform_floor=str(Fraction(4, 20 * max(envelope))),
        reflected_launch_floor=dark_control(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=1) + "\n")
