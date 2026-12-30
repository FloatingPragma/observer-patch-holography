"""Bound both free releases over all opening doors on the measured guide."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from runpy import run_path
import gzip
import json


HERE = Path(__file__).resolve().parent
GUIDE = HERE.parents[1]
single = run_path(str(HERE.parent / "read.py"))


@dataclass
class Walk:
    steps: tuple
    initial: dict
    final: dict

    @property
    def start(self):
        return self.steps[0][0]


def possible(doors, workers):
    """A first encounter chooses a door; a revisit must use its cyclic successor."""
    first, next_door, path = {}, {}, []
    terminal_words = defaultdict(list)

    def visit(u):
        if u not in workers:
            terminal_words[u].append(Walk(tuple(path), first.copy(), next_door.copy()))
            return
        old = next_door.get(u)
        for door in range(3) if old is None else (old,):
            if old is None:
                first[u] = door
            next_door[u] = (door + 1) % 3
            path.append((u, door))
            visit(doors[u][door])
            path.pop()
        if old is None:
            del first[u], next_door[u]
        else:
            next_door[u] = old

    for start in range(31):
        visit(start)
    return terminal_words


def maximum(data):
    """A vacant catch can join the guide once; the second vacant catch ends service."""
    doors = [c[0] for c in data["chart"]]
    workers = single["working"](data, 6)
    firsts = possible(doors, workers)
    best = {"all": (0, None), "reopened": (0, None)}
    for caught, opening_words in firsts.items():
        assert caught is not None
        expanded = workers | {caught}
        # A finite escape path from each active station ensures DFS terminates.
        exterior = {u for u in expanded if any(v not in expanded for v in doors[u])}
        assert all(set(doors[u]) & exterior for u in expanded - exterior)
        by_terminal = possible(doors, expanded)
        seconds = sorted(
            (p for group in by_terminal.values() for p in group),
            key=lambda p: len(p.steps),
            reverse=True,
        )
        first_walks = sorted(opening_words, key=lambda p: len(p.steps), reverse=True)
        for label in best:
            tails = (
                seconds
                if label == "all"
                else [walk for walk in seconds if caught in walk.initial]
            )
            for first in first_walks:
                if (
                    not tails
                    or len(first.steps) + len(tails[0].steps) <= best[label][0]
                ):
                    break
                for second in tails:
                    total = len(first.steps) + len(second.steps)
                    if total <= best[label][0]:
                        break
                    if any(
                        second.initial.get(u, k) != k for u, k in first.final.items()
                    ):
                        continue
                    best[label] = total, (first, second, caught)
                    break
    return best


def signed_contacts(page, chart):
    issued, received = Counter(), Counter()
    for home, tape in page.items():
        u = int(home)
        for byte in bytes.fromhex(tape):
            assert 0 <= byte < 6
            if byte < 3:
                issued[u, chart[u][0][byte]] += 1
            else:
                received[chart[u][1][byte - 3], u] += 1
    assert issued == received
    return issued


def paid_readings(level, data, archive):
    sites = data["sites"]
    workers = {sites[u] for u in single["working"](data, 6)}
    chart = {int(u): sides for u, sides in archive["chart"].items()}
    # Authenticate every door that can be used before the final absorption.
    exits = {int(v) for u in workers for v in chart[u][0]} - workers
    for u in workers | exits:
        local = sites.index(u)
        assert [v if v in sites else None for v in chart[u][0]] == [
            sites[v] if v is not None else None for v in data["chart"][local][0]
        ]
        assert all(v in chart for v in chart[u][0])

    bounds = maximum(data)
    assert bounds["all"][0] == 43
    assert bounds["reopened"][0] == (43 if level == 3 else 42)
    assert set(archive["cases"]) == {"all/same", "all/turned", "reopened/same"}
    for case, shot in archive["cases"].items():
        kind, mounting = case.split("/")
        n, (a, b, first_catch) = bounds[kind]
        grants = [sites[a.start], sites[b.start]]
        assert shot["launches"] == grants and shot["first_catch"] == sites[first_catch]
        hands = {int(u): k for u, k in shot["doors"].items()}
        predicted = Counter()
        for walk in (a, b):
            for u, side in walk.steps:
                physical = sites[u]
                predicted[physical, chart[physical][0][side]] += 1
        runs = {}
        assert set(shot["orders"]) == {"together", "12", "21"}
        if mounting == "turned":
            original = archive["cases"]["all/same"]["doors"]
            assert sum(hands.get(x, 0) != original.get(str(x), 0) for x in chart) == 1
        for order, run in shot["orders"].items():
            cuts = run["cuts"]
            assert len(cuts) == (1 if order == "together" else 2)
            final = cuts[-1]
            paid = signed_contacts(final, chart)
            if len(cuts) == 2:
                early = signed_contacts(cuts[0], chart)
                assert all(final[u].startswith(prefix) for u, prefix in cuts[0].items())
                if order == "12" and mounting == "same":
                    assert early.total() == len(a.steps)
                    assert not any(u in exits for u, v in early)
                    assert (
                        sum(m for (u, v), m in early.items() if v == sites[first_catch])
                        == 1
                    )
                    if kind == "reopened":
                        assert (
                            sum(
                                m
                                for (u, v), m in paid.items()
                                if u == sites[first_catch]
                            )
                            > 0
                        )
            if mounting == "same":
                assert paid == predicted and paid.total() == n
            else:
                assert paid.total() == (13 if level == 3 else 20)

            holdings = Counter(grants)
            for (u, v), count in paid.items():
                holdings[u] -= count
                holdings[v] += count
            terminals = sorted(u for u, k in holdings.items() if k)
            assert len(terminals) == 2 and all(
                holdings[u] == 1 and u not in workers for u in terminals
            )
            assert {int(u) for u in run["prices"]} == set(terminals)
            for home, tape in final.items():
                doors = [x for x in bytes.fromhex(tape) if x < 3]
                opening = hands.get(int(home), 0)
                assert doors == [(opening + i) % 3 for i in range(len(doors))]
            for home in terminals:
                for expected, (price, words) in zip(
                    (2, 1), run["prices"][str(home)], strict=True
                ):
                    assert price == expected
                    sale = signed_contacts(words, chart)
                    assert sale.total() == 1 and next(iter(sale))[0] == home
            runs[order] = paid
        assert runs["together"] == runs["12"] == runs["21"]
        print(
            level,
            case,
            "launch",
            grants,
            "first catch",
            sites[first_catch],
            "total payments",
            paid.total(),
            "final catchers",
            terminals,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    books = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(books) == {"3", "202"}
    for level in (3, 202):
        paid_readings(level, single["source_data"](level), books[str(level)])
