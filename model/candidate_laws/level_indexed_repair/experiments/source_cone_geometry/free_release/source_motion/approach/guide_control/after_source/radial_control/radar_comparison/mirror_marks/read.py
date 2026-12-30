"""Check all tickets, mirror brackets, and a common three-clock timing account."""

from collections import Counter
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RADAR = run_path(str(HERE.parent / "read.py"))
load, books = RADAR["load"], RADAR["BOOKS"]


def check(shot, name, sites, chart, control):
    _, p, y, f, o = sites
    events, tickets, order = books(shot["prior"], shot["words"], chart)
    old, old_tickets, _ = books(control["prior"], control["words"], chart)

    def edges(a, b):
        return sorted((u, v) for u, v in tickets.items() if (u[0], v[0]) == (a, b))

    def callers(j):
        return {u[0] for u, v in tickets.items() if v[0] == j}

    (f_driver,) = callers(f) - {y}
    (o_driver,) = callers(o) - {y}
    assert len({p, f_driver, o_driver, y, f, o}) == 6
    trigger = 6 if name == "late" else 2
    fixed = {}
    marks = {}
    for site, driver, phase in ((y, p, 0), (f, f_driver, 256), (o, o_driver, 768)):
        marks[site] = [v for u, v in edges(driver, site)]
        assert len(marks[site]) == 14
        for j, node in enumerate(marks[site], 1):
            fixed[node] = (1024 * j + phase, 0, 0)
    old_y = sorted((n[1], w % 8) for n, w in old.items() if n[0] == y)
    assert old_y == sorted((n[1], w % 8) for n, w in events.items() if n[0] == y)
    pulse = {u for u in tickets if u[0] == y}
    responses = {v for u, v in tickets.items() if u[0] in (f, o)}
    assert len(pulse) == 3
    for i, u in enumerate(sorted(pulse)):
        fixed[u] = (1024 * trigger + 512 + 8 * i, 0, 0)
    for i, v in enumerate(sorted(responses)):
        fixed[v] = (1024 * (trigger + 1) + 96 + 8 * i, 0, 0)
    retained = {}
    for j, letter in ((f, "F"), (o, "O")):
        ((u, x),) = edges(y, j)
        basis = (1, 0) if j == f else (0, 1)
        fixed[x] = (fixed[u][0], *basis)
        back = edges(j, y)
        assert len(back) == int(name in ("both", "late", letter))
        if back:
            ((z, v),) = back
            fixed[z] = (fixed[v][0], -basis[0], -basis[1])
            extent = sum(x < m < z for m in marks[j])
            assert extent == int(j == o)
            retained[letter] = (u[1], v[1], extent)
            assert (u, v) == (
                next(n for n, a in old_tickets.items() if n[0] == y and a[0] == j),
                next(a for n, a in old_tickets.items() if n[0] == j and a[0] == y),
            )
    # Dates use units of 1/1024 Y period. For any assigned reciprocal transit
    # 0 < D_F,D_O <= 32 in these units, show every fixed ancestor strictly
    # precedes every fixed descendant. Free dates extend on the finite DAG.
    frontier = {}
    for node in TopologicalSorter(order).static_order():
        reachable = set().union(*(frontier[u] for u in order[node]))
        if node not in fixed:
            frontier[node] = reachable
            continue
        for prev in reachable:
            base, bf, bo = (
                a - b for a, b in zip(fixed[node], fixed[prev], strict=True)
            )
            smallest = base + 32 * (min(0, bf) + min(0, bo))
            assert smallest > 0 or (smallest == 0 and max(bf, bo) > 0), (
                name,
                node,
                prev,
            )
        frontier[node] = {node}
    return retained


def main():
    data = load(HERE / "clocked.json.gz")
    old = load(HERE.parent / "returns.json.gz")
    n = Counter()
    for w, box in data.items():
        for key, row in box["panels"].items():
            twin = old[w]["panels"][key]
            assert (
                row["flight"] == twin["flight"]
                and row["caught_bids"] == twin["caught_bids"]
            )
            for i, arm in row["arms"].items():
                ref = twin["arms"][i]
                assert (
                    arm["preparation"] == ref["preparation"]
                    and arm["opening_bids"] == ref["opening_bids"]
                )
                for name, shot in arm["shots"].items():
                    before = ref["shots"][name]
                    assert shot["closing_bids"] == before["closing_bids"]
                    ret = check(shot, name, row["landmarks"], box["roster"], before)
                    if (
                        key.startswith("bypass/")
                        and key.endswith("788132")
                        and i == "0"
                        and name == "both"
                    ):
                        assert ret == {"F": (9, 14, 0), "O": (11, 13, 1)}
                    for lab, (_, _, count) in ret.items():
                        n[lab, count] += 1
    assert n == {("F", 0): 144, ("O", 1): 144}
    print(
        "Across 288 measured turns, F hears zero enclosed pilots in all 144, O hears one in all 144."
    )
    print(
        "Common phases Y=0, F=1/4 and O=3/4 admit any two positive reciprocal transits through 1/32 period."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
