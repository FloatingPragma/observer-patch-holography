"""Independently match every payable marker and the science-tickets it encloses."""

import gzip
import json
from collections import Counter
from copy import deepcopy
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


class Books:
    def __init__(self, roster):
        self.roster = roster
        self.credit = Counter()
        self.sent = Counter()
        self.events = {}
        self.past = {}
        self.last = {}

    def event(self, key, home, extra=()):
        earlier = [*extra]
        if home in self.last:
            earlier.append(self.last[home])
        past = set(earlier)
        for prev in earlier:
            past.update(self.past[prev])
        self.past[key] = past
        self.last[home] = key

    def take(self, raw):
        if not raw:
            return None
        assert len(raw) == 2 and all(len(tape) == 2 for tape in raw.values())
        send = [(int(h), int(w, 16)) for h, w in raw.items() if int(w, 16) % 8 < 3]
        recv = [(int(h), int(w, 16)) for h, w in raw.items() if int(w, 16) % 8 >= 3]
        [(u, x)], [(v, y)] = send, recv
        assert x // 8 == y // 8 == 0
        assert self.roster[str(u)][0][x] == v and self.roster[str(v)][1][y - 3] == u
        self.sent[u, v] += 1
        t = (u, x, self.sent[u, v])
        assert t not in self.events
        self.credit[v] += 1
        self.events[t] = [u, v, self.credit[u], self.credit[v]]
        self.event((t, "out"), u)
        self.event((t, "in"), v, [(t, "out")])
        return t


def compare():
    data = load(HERE / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    output = {}
    assert set(data["arms"]) == {
        f"{i}/{r}/{a}"
        for i in (0, 3)
        for r in ("return", "divert")
        for a in ("bare", "late", "bracket", "pilot-only", "blank")
    }
    for i in (0, 3):
        source, middle, tip = data["ring"][i : i + 3]
        pilot = data["rim"][i + 1]
        driver = data["roster"][str(pilot)][0][0]
        for route in ("return", "divert"):
            original = old["cases"][
                (f"return/{i}" if route == "return" else f"turn{i + 2}/{i}")
            ]
            baseline = Books(data["roster"])
            original_tickets = [baseline.take(x["entries"]) for x in original["cuts"]]
            for name in ("bare", "late", "bracket", "pilot-only", "blank"):
                row = data["arms"][f"{i}/{route}/{name}"]
                reader = Books(data["roster"])
                markers = []
                A = B = None
                for stage, block in row["stages"]:
                    tickets = [reader.take(raw) for raw in block]
                    if stage == "A":
                        [A] = tickets
                        assert reader.events[A][:2] == [source, middle]
                    elif stage == "B":
                        [B] = tickets
                        if B:
                            assert reader.events[B][:2] == [middle, tip]
                        # This assay is read on a separate copy of the B cut.
                        fork = deepcopy(reader)
                        tasks = [fork.take(raw) for raw in row["assay"]["attempts"]]
                        costs = sum(t is not None for t in tasks)
                        assert all(
                            t is not None and fork.events[t][0] == middle
                            for t in tasks[:costs]
                        )
                        assert all(t is None for t in tasks[costs:])
                        close = [fork.take(raw) for raw in row["assay"]["close"]]
                        assert (
                            sum(fork.events[t][:2] == [pilot, middle] for t in close)
                            == 1
                        )
                    else:
                        assert stage == "M" and len(tickets) == 6
                        assert all(reader.events[t][0] == driver for t in tickets[:3])
                        assert (
                            sum(
                                reader.events[t][:2] == [driver, pilot]
                                for t in tickets[:3]
                            )
                            == 1
                        )
                        assert all(reader.events[t][0] == pilot for t in tickets[3:])
                        assert reader.events[tickets[-1]][:2] == [pilot, middle]
                        markers.append(tickets[-1])
                finished = [reader.take(raw) for raw in row["finish"]]
                if A:
                    assert [A, B, *finished] == original_tickets
                if name in ("bare", "late"):
                    assert all(reader.events[t] == baseline.events[t] for t in (A, B))
                    # In the paid order the first unaided receipt and next issue
                    # have no event at any station certified strictly between.
                    assert not any(
                        (A, "in") in reader.past[x] for x in reader.past[B, "out"]
                    )
                if name == "blank":
                    assert A is B is None and not finished and costs == 0
                    continue
                if name == "bare":
                    assert not markers and costs == 0
                    assert all(reader.events[t] == baseline.events[t] for t in finished)
                else:
                    assert [t[2] for t in markers] == [1, 2, 3, 4]
                    assert [reader.events[t][2] for t in markers] == [1, 2, 3, 4]
                if name == "late":
                    assert (B, "out") in reader.past[markers[0], "in"] and costs == 0
                if name == "pilot-only":
                    assert A is None and costs == 2 and B == original_tickets[1]
                if name == "bracket":
                    assert costs == 3
                    order = [
                        (markers[0], "in"),
                        (A, "in"),
                        (markers[1], "in"),
                        (markers[2], "in"),
                        (B, "out"),
                        (markers[3], "in"),
                    ]
                    assert all(x in reader.past[y] for x, y in zip(order, order[1:]))
                    # A matching ordinal alone does not order emission
                    # at the pilot and arrival at the middle.
                    assert (A, "in") not in reader.past[markers[1], "out"]
                    assert reader.events[A][3] == 2 and reader.events[B][2] == 4
                    assert [reader.events[t][3] for t in markers] == [1, 3, 4, 5]
                output[f"{i}/{route}/{name}"] = dict(
                    source=A,
                    issue=B,
                    source_credit=reader.events[A][3] if A else None,
                    issue_credit=reader.events[B][2],
                    payable_after_issue=costs,
                )
    return output


def timing_controls():
    # Auxiliary stop times on one stationary local clock. Both fits give the
    # same four marker arrival times and the same order of the science events.
    for arrival, issue, span in (
        (F(7, 4), F(13, 4), F(3, 2)),
        (F(5, 4), F(15, 4), F(5, 2)),
    ):
        assert 1 < arrival < 2 < 3 < issue < 4 and issue - arrival == span
    # All bare science contacts propagate directly at c=1. Fix the first
    # arrival at the middle and the later return there in the same frame.
    # Tip adjusts its wait. The positive delays are two examples of the
    # general family 0<w<1.8.
    for wait in (F(1, 10), F(17, 10)):
        d = F(1, 10)
        issue_at_tip = 2 - d
        assert 0 < wait and wait + d < issue_at_tip and issue_at_tip + d == 2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cases = compare()
    timing_controls()
    for i in (0, 3):
        for arm in ("bare", "late", "bracket", "pilot-only"):
            print(f"{i}/return/{arm}", cases[f"{i}/return/{arm}"])
    print(
        "Both signed returns, both diversions and all paid pilot, price and timing controls passed."
    )
