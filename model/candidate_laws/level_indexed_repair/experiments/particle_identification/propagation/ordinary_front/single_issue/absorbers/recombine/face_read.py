"""Verify the bilateral door assays, then compare measured face changes to the bills."""

from collections import Counter, defaultdict
from itertools import pairwise, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
REC = run_path(str(HERE / "read.py"))
FACES = (*REC["FACES"], (1617, 1640, 1577, 1936, 2033, 1992))
load = REC["OLD"]["load"]


def score():
    books = load(HERE / "books.json.gz")["rows"]
    panels = load(HERE / "faces.json.gz")
    chart = load(HERE.parents[2] / "books.json.gz")["charts"]
    panels_seen = {}
    stations = sorted(set().union(*FACES))
    assert len(stations) == 18 and len(panels) == 24
    for i, j, mode in product(range(2), range(2), REC["MODES"]):
        key = f"{i}{j}/{mode}"
        shot = books[f"0/{i}{j}/1/{mode}"]
        marks = defaultdict(int, {158: 1})
        credits, debits = Counter(), Counter()
        events = Counter()
        for name, book in shot["science"].items():
            u = int(name)
            for _, words in book:
                for b in bytes.fromhex(words):
                    k = b % 8
                    if k < 3:
                        debits[u] += 1
                        events[u, chart[name][0][k]] += 1
                    else:
                        credits[u] += 1
                        marks[u] |= b // 8
        doors = {}
        for u, ticket in zip(stations, panels[key], strict=True):
            payer, payee, issue, receipt, date_u, date_v = ticket
            v = int(payee)
            side = issue % 8
            assert int(payer) == u and 0 <= side < 3 and chart[payer][0][side] == v
            assert issue // 8 == marks[u] and receipt == 8 * marks[u] + 3 + chart[
                payee
            ][1].index(u)
            marks[v] |= marks[u]
            debits[u] += 1
            credits[v] += 1
            assert (debits[u], credits[v]) == (date_u, date_v)
            doors[u] = side
        values = []
        flows = []
        for f in FACES:
            value = 0
            for n, u in enumerate(f):
                p = chart[str(u)][0]
                left, right = p.index(f[n - 1]), p.index(f[(n + 1) % 6])
                assert (right - left) % 3 == 2
                value += int(left < doors[u]) - int(right < doors[u])
            values.append(value)
            flows.append(
                sum(events[u, v] - events[v, u] for u, v in pairwise((*f, f[0])))
            )
        panels_seen[i, j, mode] = (tuple(values), tuple(flows))
    for i, j, mode in product(range(2), range(2), REC["MODES"]):
        ground = panels_seen[i, j, "dark"][0]
        panel, flows = panels_seen[i, j, mode]
        active = (
            ()
            if mode == "dark"
            else (0, 1)
            if mode == "both"
            else (int(mode.startswith("right")),)
        )
        expect = tuple(
            (3 - 6 * b) if a in active else 0 for a, b in enumerate((i, j))
        ) + (int(bool(active)),)
        assert flows == expect and tuple(g - p for g, p in zip(ground, panel)) == expect
    print(
        "432 bilateral door probes. Relative to dark, the arm faces change by −3 or +3 when lit; every lit held catcher face changes by −1."
    )
    print(
        "These three paid faces agree with the oriented currents on the corresponding bonds at the same cut."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    score()
