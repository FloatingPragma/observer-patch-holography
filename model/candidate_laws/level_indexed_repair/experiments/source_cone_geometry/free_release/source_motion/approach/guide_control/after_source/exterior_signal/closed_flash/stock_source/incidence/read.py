"""Check the exact joint recurrence against every issued and received native ticket."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
ORDERS = {
    "archived": (2, 5, 2, 5, 2, 2),
    "grouped": (2, 2, 2, 2, 5, 5),
    "alternate": (2, 5),
}


class Detector:
    def __init__(self, prior, homes, holes):
        self.prior = dict(prior)
        self.holes = set(holes)
        self.next = {}
        for h in homes:
            paid = [w % 8 for w in bytes.fromhex(prior[str(h)]) if w % 8 < 3]
            self.next[h] = (paid[-1] + 1) % 3
        self.counts = Counter()

    def state(self):
        return tuple(self.next.values()), frozenset(self.holes)

    def check(self, shot, chart, screen):
        emitter, detected, suffix = shot
        events, tickets, _ = BASE["books"](self.prior, suffix, chart)
        route = BASE["ordinary"](emitter, tickets, set())
        assert len(route) == len(tickets)
        h = emitter
        observed = None
        for u, v in route:
            assert h == u[0] and h not in self.holes and h not in screen
            k = self.next[h]
            assert events[u] % 8 == k
            self.next[h] = (k + 1) % 3
            h = chart[str(h)]["doors"][k]
            assert v[0] == h and chart[str(h)]["incoming"][events[v] % 8 - 3] == u[0]
        if h in self.holes:
            self.holes.remove(h)
            assert detected is None
        else:
            assert h in screen and h == detected
            observed = (h, events[route[-1][1]] % 8 - 3)
        self.counts[observed] += 1
        for key, append in suffix.items():
            self.prior[key] += append
        return observed


def audit(panel, captures):
    rig = panel["trials"]["ring"]
    chart, ring = panel["roster"], panel["ring"]
    homes = list(dict.fromkeys(ring))
    screen = set(rig["layers"][0])
    assert len(homes) == len(screen) == 7
    assert all(v in set(homes) | screen for h in homes for v in chart[str(h)]["doors"])
    prior = dict(rig["initial"])
    assert BASE["LAB"]["follow"](ring[0], rig["drive"], prior, chart)[0] == ring
    held, empty_bid, full_bid = rig["standards"]["drive/held"]
    assert held == [ring[1], ring[4]]
    for i, bid in ((0, empty_bid), (1, full_bid)):
        BASE["prices"](bid, prior, chart, {h: i for h in held})
    (target,) = [h for h in screen if h % 1000000 == 788146]
    port = (target, 0)
    checkpoints = {}
    output = []
    for name, pattern in ORDERS.items():
        arms = captures[name]
        if name == "archived":
            for arm, data in arms.items():
                assert data[:96] == rig["shots"][f"drive/held/near/0/{arm}"]["captures"]
        early = Detector(prior, homes, ())
        blank = Detector(prior, homes, held)
        seen = {}
        repeat = None
        results = []
        after = {}
        for i, (left, right) in enumerate(
            zip(arms["early"], arms["blank"], strict=True)
        ):
            phase = i % len(pattern)
            state = early.state(), blank.state(), phase
            if repeat is None and state in seen:
                repeat = (seen[state], i - seen[state])
            seen.setdefault(state, i)
            h = ring[pattern[phase]]
            assert left[0] == right[0] == h
            results.append(
                (h, early.check(left, chart, screen), blank.check(right, chart, screen))
            )
            excess = early.counts.copy()
            excess.subtract(blank.counts)
            assert all(value >= 0 for door, value in excess.items() if door is not None)
            assert -2 <= excess[None] <= 0 and sum(excess.values()) == 0
            if (i + 1) % 6 == 0 and i < 300:
                after[i + 1] = (early.counts.copy(), blank.counts.copy())
        start, period = repeat
        assert (start, period) == {
            "archived": (8, 144),
            "grouped": (9, 144),
            "alternate": (9, 816),
        }[name]
        block = results[start : start + period]
        assert (
            results[start + period :]
            == (block * ((len(results) - start) // period))[
                : len(results) - start - period
            ]
        )
        early_table = Counter((emitter, early_hit) for emitter, early_hit, _ in block)
        blank_table = Counter((emitter, blank_hit) for emitter, _, blank_hit in block)
        diff = early_table.copy()
        diff.subtract(blank_table)
        assert all(d is not None for h, d in diff)
        for d in {door for _, door in diff}:
            assert diff[ring[2], d] + diff[ring[5], d] == 0
        readings = tuple(
            (early_table[h, port], blank_table[h, port]) for h in (ring[2], ring[5])
        )
        assert (
            readings
            == {
                "archived": ((9, 4), (7, 12)),
                "grouped": ((6, 8), (10, 8)),
                "alternate": ((32, 32), (72, 72)),
            }[name]
        )
        if name == "alternate":
            assert all(v == 0 for v in diff.values())
        if name == "archived":
            checkpoints = after
        if name == "grouped":
            assert (
                after == checkpoints
            )  # equal per-emitter grants at each six-release prefix
        output.append(
            (
                name,
                start,
                period,
                readings,
                tuple(
                    sum(max(0, v) for (k, _), v in diff.items() if k == h)
                    for h in (ring[2], ring[5])
                ),
            )
        )
    return output


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = BASE["load"](HERE / "books.json.gz")
    reference = BASE["load"](HERE.parent / "books.json.gz")
    one = audit(reference["14"], data["14"])
    assert one == audit(reference["18"], data["18"])
    for name, start, period, readings, positive in one:
        print(
            name,
            "joint recurrence from prefix",
            start,
            "of period",
            period,
            "target early/blank by emitter",
            readings,
            "total positive differences",
            positive,
        )
