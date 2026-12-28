"""Cross-check a duration on disjoint journals. The emitter supplies only ticket pairing."""

from collections import Counter
from itertools import combinations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
clock = runpy.run_path(str(HERE / "clocks.py"))


def readings(group, home, slots):
    """Use one panel. Read an interval from the first indicated receipt to each later one."""
    assert set(group) == clock["ZONES"][home]
    graph, marks, incoming = clock["graph"](group)
    dates = clock["label"](graph)
    tickets = incoming[0, home]
    origin = tickets[slots[0] - 1]
    ref, start = dates[origin]
    credit, payers = marks[origin]
    for slot in slots[1:]:
        end = tickets[slot - 1]
        assert end[1] > origin[1]
        component, finish = dates[end]
        after, final = marks[end]
        span = None
        if component == ref:
            assert finish > start and (finish - start) % 2 == 0
            span = (finish - start) // 2
        yield (span, len(payers) == len(final), after - credit,
               end[1] - origin[1], payers, final, origin[1], end[1])


def experiments():
    for setting, sites in clock["records"](held=True):
        offers = list(clock["broadcasts"](sites[0]))
        for a, b in combinations(clock["LISTENERS"], 2):
            paired = [e for e in offers if a in e and b in e]
            if len(paired) < 2:
                yield setting, (a, b), [], []
                continue

            def measure(h):
                group = clock["subset"](sites, clock["ZONES"][h])
                return list(readings(group, h, [e[h] for e in paired]))

            # Finish predictions before supplying any site from the second group.
            predicted = measure(a)
            reported = measure(b)
            yield setting, (a, b), predicted, reported


def score():
    counts = Counter()
    examples = {}
    per_pair = Counter()
    for setting, pair, aa, bb in experiments():
        counts["arms"] += 1
        counts["short"] += not aa
        assert len(aa) == len(bb)
        for i, (x, y) in enumerate(zip(aa, bb)):
            counts["queries"] += 1
            if x[0] is None or y[0] is None:
                counts["unlinked"] += 1
                continue
            assert x[0] == y[0]
            key = setting, pair, i + 2, x, y
            if not (x[1] and y[1]):
                counts["offset"] += 1
                examples.setdefault("offset", key)
                continue
            counts["fixed"] += 1
            per_pair[pair] += 1
            counts["credit"] += x[2] != y[2]
            counts["blocks"] += x[3] != y[3]
            counts["different"] += x[2] != y[2] and x[3] != y[3]
            counts["all_new"] += x[0] != x[3] and x[0] != y[3]
            if x[2] != y[2] and x[3] != y[3]:
                examples.setdefault("different", key)
            if x[4] != x[5] or y[4] != y[5]:
                counts["payer"] += 1
                examples.setdefault("payer", key)
            if i + 1 < len(bb) and bb[i+1][0] is not None and bb[i+1][1]:
                assert bb[i+1][0] > x[0]
                counts["shift"] += 1
    return counts, per_pair, examples


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(score())
