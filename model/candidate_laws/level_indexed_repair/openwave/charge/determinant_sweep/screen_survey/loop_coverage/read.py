"""Coverage of reciprocal scalar link comparisons on the paid two-lane chart."""

from collections import Counter, deque
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SURVEY = HERE.parent
SINGLE = run_path(str(SURVEY / "double_pass/read.py"))


def oriented_edge(u, v):
    return (u, v) if u < v else (v, u)


def chord_index(edges):
    """Remove a tree: integer circulations are freely specified on its chords."""
    graph = {}
    for u, v in sorted(edges):
        graph.setdefault(u, []).append(v)
        graph.setdefault(v, []).append(u)
    reached, tree = {0}, set()
    pending = deque([0])
    while pending:
        u = pending.popleft()
        for v in graph[u]:
            if v not in reached:
                reached.add(v)
                pending.append(v)
                tree.add(oriented_edge(u, v))
    assert reached == set(graph) and len(tree) == len(graph) - 1
    return {edge: i for i, edge in enumerate(sorted(edges - tree))}


def coordinates(walk, chords):
    row = Counter()
    for u, v in pairwise(walk):
        edge = oriented_edge(u, v)
        if edge in chords:
            row[chords[edge]] += 1 if u < v else -1
    return {i: v for i, v in row.items() if v}


def unit_elimination(rows, size, target):
    """Integer row operations, with unit pivots; solve one half-turn control."""
    assert len(rows) == size
    equations = [(row.copy(), int(n == target)) for n, row in enumerate(rows)]
    saved = []
    while equations:
        pivots = [(len(row), a, n) for n, (row, _) in enumerate(equations)
                  for a, v in row.items() if abs(v) == 1]
        if not pivots:
            raise ValueError(f"No unit pivot after {len(saved)} of {size} rows")
        _, col, idx = min(pivots)
        pivot, right = equations.pop(idx)
        saved.append((col, pivot, right))
        updated = []
        for row, b in equations:
            factor = row.get(col, 0) * pivot[col]
            if factor:
                for j, v in pivot.items():
                    row[j] = row.get(j, 0) - factor * v
                    if not row[j]:
                        del row[j]
                b -= factor * right
            updated.append((row, b))
        equations = updated
    solution = {}
    for col, row, b in reversed(saved):
        solution[col] = (b - sum(v * solution[a] for a, v in row.items() if a != col)) * row[col]
    assert [sum(v * solution[a] for a, v in row.items()) for row in rows] == [
        int(i == target) for i in range(size)]
    return {i for i, v in solution.items() if v % 2}


def audit(level):
    archive = SINGLE["load"](SURVEY / f"double_pass/level{level}.json.gz")
    caught = SINGLE["load"](HERE / f"receiver{level}.json.gz")
    chart = {int(k): v for k, v in archive["charts"].items()}
    drain = archive["drain"]
    mesh = SINGLE["SURVEY"](level, drain)
    home_edges = {oriented_edge(tri, mesh.sides[b, a][0])
                  for (a, b), (tri, _) in mesh.sides.items()
                  if drain not in (tri, mesh.sides[b, a][0])}
    edges = {(2*u + lane, 2*v + (1-lane)) for u, v in home_edges for lane in (0, 1)}
    chords = chord_index(edges)
    cases = [r for _, r in mesh.based() if r]
    standard, extra, odd = [], [], []
    visits = 0
    different_payers = []
    same_arrival = Counter()
    half_reference = None
    long_reference = None
    target_book, source_books, witnesses = None, [], []
    for j, (ring, book) in enumerate(zip(cases, archive["arms"], strict=True)):
        length = len(ring)
        laps = {}
        for sense in (1, -1):
            for lane in (0, 1):
                prefix = f"{sense}/{lane}/"
                walk = SINGLE["follow"](book[prefix + "free"], chart, archive["sink"], lane)
                stop = SINGLE["follow"](book[prefix + "first_stop"], chart, archive["sink"], lane)
                assert stop == walk[:2]
                arm = ring if sense == 1 else [0, *ring[:0:-1]]
                n = length * (1 + length % 2)
                assert [u // 2 for u in walk[:n+1]] == arm * (1 + length % 2) + [0]
                assert walk[n] == lane and walk[length] == lane ^ (length % 2)
                assert all(oriented_edge(u, v) in edges for u, v in pairwise(walk[:n+1]))
                if length % 2:
                    midway = SINGLE["follow"](book[prefix + "second_stop"], chart, archive["sink"], lane)
                    assert midway == walk[:length+2]
                laps[sense, lane] = walk[:length+1]
                visits += n
        for lane in (0, 1):
            end = lane ^ (length % 2)
            assert laps[1, lane] == laps[-1, end][::-1]
        if length % 2 == 0:
            standard.extend(coordinates(laps[1, lane], chords) for lane in (0, 1))
            continue
        standard.append(coordinates(laps[1, 0] + laps[1, 1][1:], chords))
        odd.append(j)
        landed = caught[str(j)]
        path = laps[-1, 0]
        for mode, wanted in (("free", path), ("blocked", path[:2])):
            run = landed[mode]
            paid = SINGLE["follow"](run["flight"], chart, archive["sink"], 0)
            assert paid == wanted
            target = run["target"]
            assert target[0]["hand"] == target[0]["stock"] == 0
            assert target[0]["owner"] == ["0", 1]
            price = 1 if mode == "free" else 2
            assert run["bids"] == [[b, 8] for b in range(price)] + [[price, 0]]
            assert target[-1]["kind"] == "debit" and target[-1]["grantsSincePrevious"] == [1]*price
            assert target[-1]["clock"]["credit"] == int(mode == "free")
            assert run["payee"]["kind"] == "credit" and run["payee"]["peer"] == ["0", 1]
            assert run["payee"]["contact"] == target[-1]["contact"]
            assert run["payee"]["packetLabels"] == target[-1]["packetLabels"] == int(mode == "free")
            assert target[-1]["peer"] == run["payee"]["owner"]
            if mode == "free":
                assert [r["kind"] for r in target] == ["opening", "credit", "debit"]
                assert target[1]["peer"] == [str(path[-2]//2), path[-2]%2]
                assert [r["kind"] for r in run["launcher"]] == ["opening", "debit"]
                source_books.append(run["launcher"])
                if target_book is None:
                    target_book = target
                assert target == target_book
            else:
                assert len(target) == 2
        if half_reference is None:
            half_reference = laps[1, 0]
            reverse_reference = laps[-1, 0]
        else:
            ref = half_reference
            assert (ref[0], ref[-1]) == (laps[1, 0][0], laps[1, 0][-1]) == (0, 1)
            # Use the observed reverse flights. Compare K (nine contacts)
            # with H (five), then every other odd path with K. The latter
            # pairs share both endpoint notebooks through the priced job.
            common = reverse_reference if long_reference is None else long_reference
            current = laps[-1, 0]
            extra.append(coordinates(current + common[-2::-1], chords))
            witnesses.append((len(common)-1, len(current)-1))
            if long_reference is None:
                long_reference = current
            else:
                assert source_books[-1] == source_books[1] != source_books[0]
            # At the common prefix's last register, both arms actually pay;
            # the first outgoing counterpart there tells those arms apart.
            k = next(i for i, (u, v) in enumerate(zip(common, current)) if u != v)
            sender = current[k-1]
            assert sender == common[k-1] and sender not in current[:k-1]
            assert sender not in common[:k-1]
            different_payers.append((sender, common[k], current[k]))
            same_arrival[1] += int(laps[1, 0][-2] == ref[-2])
            same_arrival[-1] += int(current[-2] == reverse_reference[-2])
    rows = standard + extra
    assert set(map(int, caught)) == set(odd)
    target = len(standard) + 1
    changed = unit_elimination(rows, len(chords), target)
    return dict(homes=len(mesh.faces)-1, edges=len(edges), contours=len(cases),
                comparisons=len(standard), additional=len(extra), rank=len(chords),
                odd=len(odd), matched=len(extra)-1, payer=2*int(target_book[1]["peer"][0])+target_book[1]["peer"][1],
                witness_contour=odd[2], lengths=witnesses[1], witness_branch=different_payers[1],
                comparable_payer=len(different_payers), same_first_receipt=dict(same_arrival),
                flipped=[edge for edge, i in chords.items() if i in changed],
                bilateral_transfers=visits)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    results = [audit(level) for level in (1, 2)]
    small, large = results
    for level, result in enumerate(results, 1):
        print(level, result)
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "retained-loop-phase-coverage" and deck["rows"] == ["OW-01", "OW-12"]
    readings = [[value["value"] for value in frame["values"]] for frame in deck["frames"]]
    def paired(a, b):
        return f"{a} / {b}"
    assert readings == [
        [paired(small["odd"], large["odd"]), paired(1, 2)],
        [paired(*large["lengths"]), paired(*large["witness_branch"][1:])],
        [str(large[key]) for key in ("comparisons", "additional", "rank")],
    ]
    assert all((HERE / frame["evidence"]).is_file() for frame in deck["frames"])
