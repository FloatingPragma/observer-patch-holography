"""Can the newly occupied readers determine 110's missing duration ratios?"""

from collections import Counter
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HOME = Path(__file__).resolve().parents[1]
PULSE = run_path(str(HOME / "pulse" / "blind.py"))
READ = run_path(str(HOME / "readings.py"))
TEST = READ["TEST"]
CLOSE = TEST["CLOSE"]
R = TEST["step"]
Z, S = TEST["z"], TEST["mix"]
add, reduce_row = CLOSE["add"], CLOSE["reduce_row"]

# First interval at 233, cold minus resident, long interval, local gap at 186.
CASES = {
    "A": (10, 91, 39, 56),
    "0": (9, 52, 27, 29),
    "5": (9, 58, 28, 34),
    "14": (8, 60, 31, 32),
    "B": (10, 86, 36, 54),
}
MOVE_Z = {(110, 83): 1, (83, 114): -1, (190, 237): -1}
MOVE_S = {(2, 11): 1, (11, 24): -1, (190, 237): -1}


def expanded(panel):
    words, row = panel
    pred, succ, rc, old = TEST["register"](panel)
    resident = {int(v): s[0] for v, s in row["start"].items() if s[2] == 1}
    graph, _, _ = PULSE["boundary"](words, resident, {}, True)
    cold = words.keys() - resident.keys()
    for v in cold:
        w = words[v]
        assert sum(2 * inc - 1 for inc, _ in w) == 1
        # A new worker numbers its receipts from the cut.
        n = 0
        for j, (inc, _) in enumerate(w):
            if inc:
                n += 1
                if n > 1 and (j + 1 == len(w) or not w[j + 1][0]):
                    rc[v, n] = (v, j)
    edges = [(rc[p], rc[q]) for p, ends in graph.items() for q in ends]
    assert set(old) < set(edges)
    return pred, succ, rc, edges, cold


def control(move, cold, path, root, edges):
    """Leave every entry of every newly occupied reader unchanged."""
    assert all(not set(link) & cold for link in move)
    change = {
        p: sum(n * move.get(e, 0) for e, n in row.items()) for p, row in path.items()
    }
    origin = {}
    for p, d in change.items():
        if p[0] in cold:
            assert origin.setdefault(root[p], d) == d
    # Nonvertices keep their dates. Scaling a strict integer fit by ten
    # accommodates any signed sum of the two perturbations.
    shift = {p: d - origin.get(root[p], 0) for p, d in change.items()}
    assert max(map(abs, shift.values())) <= 2
    assert all(not d for p, d in shift.items() if p[0] in cold)
    for p, q in edges:
        assert shift[q] - shift[p] == move.get((p[0], q[0]), 0)
    return tuple(sum(x * move.get(k, 0) for k, x in form.items()) for form in (R, Z, S))


def trio(key, rc, edges, cold, gap, zero):
    p, n, g, j = CASES[key]
    assert 233 in cold and not {149, 186} & cold
    for a, b, c in ((16, 9, 3), (19, 12, 5), (22, 15, 6)):
        assert (rc[149, a], rc[186, b]) in edges
        assert (rc[186, b], rc[233, c]) in edges

    # Free just the last handoff and move both terminal closes by one.
    tail = {rc[233, 6], rc[280, 4]}
    assert (rc[233, 6], rc[280, 4]) in edges
    assert [(a, b) for a, b in edges if (a in tail) != (b in tail)] == [
        (rc[186, 15], rc[233, 6])
    ]

    def expect(form, rounds, correction=None):
        assert zero(add(add(form, R, -rounds), correction or {}, -1))

    total = add(Z, S) if key == "B" else Z
    last = gap(233, 5, 6)
    h = gap(149, 12, 13)
    for u, a, b, c in ((149, 16, 19, 22), (186, 9, 12, 15), (233, 3, 5, 6)):
        expect(gap(u, a, b), p)
        expect(add(gap(u, b, c), last, -1), 0)
    expect(gap(149, 14, 15), 2)
    expect(add(last, h, -1), n, total)
    expect(gap(149, 19, 20), n - 3, total)
    expect(gap(149, 20, 21), 3)
    expect(add(gap(149, 21, 22), h, -1), 0)
    expect(gap(186, 7, 8), 1)
    expect(gap(186, 13, 14), j, Z)
    expect(gap(110, 21, 22), 1)
    expect(gap(110, 28, 29), g, S if key == "B" else {})
    expect(gap(110, 29, 30), 1, Z)
    assert zero(Z) == (key in ("5", "14"))
    if key == "B":
        expect(gap(3, 160, 161), 7, S)
        expect(gap(3, 161, 162), 1, add({}, S, -1))
        expect(gap(3, 162, 163), 27, total)


def check(panel, key, shared):
    pred, succ, rc, edges, cold = expanded(panel)
    basis = {}
    path, root = CLOSE["forest"](edges, basis)
    CLOSE["fit"](pred, succ, edges, path, root, signs=(0,))
    if key not in ("5", "14"):
        assert control(MOVE_Z, cold, path, root, edges) == (0, 1, 0)
    if key == "B":
        assert control(MOVE_S, cold, path, root, edges) == (0, 0, 1)

    def gap(u, a, b):
        x, y = rc[u, a], rc[u, b]
        assert root[x] == root[y]
        return add(path[y], path[x], -1)

    def zero(d):
        return not reduce_row(d, basis)

    if key in CASES:
        trio(key, rc, edges, cold, gap, zero)
    residuals = []
    counts = Counter()
    if shared is not None:
        for row in basis.values():
            reduce_row(row, shared, True)
        for u in (0, 5):
            for a, b in pairwise(sorted(x for v, x in rc if u == v)):
                d = gap(u, a, b)
                rounds, odd = divmod(sum(d.values()), 2)
                assert not odd and rounds > 0
                error = add(d, R, -rounds)
                residuals.append(error)
                if zero(error):
                    counts["fixed"] += 1
                elif zero(add(error, Z, -1)):
                    counts["Z"] += 1
                else:
                    assert key == "B" and zero(add(error, S, -1))
                    counts["S"] += 1
    return counts, residuals


def main():
    source = TEST["R"]["LOOPS"]
    for name, digest in (
        ("source", "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"),
        (
            "listener",
            "bc07894a9859948aa952ee97e005210f9cc8ecfc1738e63f0a5214dfaa78dd9c",
        ),
    ):
        assert sha256((source / (name + ".json.gz")).read_bytes()).hexdigest() == digest
    panels = list(TEST["R"]["H"]["panels"]())
    shared, counts, residuals = {}, Counter(), []
    assert len(panels) == 8
    for i, panel in enumerate(panels):
        key = ("original A", "original B", "A", "B")[i % 4]
        current, rows = check(panel, key, shared)
        counts.update(current)
        residuals.extend(rows)
    assert counts == {"fixed": 814, "Z": 8, "S": 4}
    assert len(shared) == 227 and not reduce_row(S, shared) and reduce_row(Z, shared)
    free = [row for row in residuals if reduce_row(row, shared)]
    assert len(residuals) == 826 and len(free) == 8
    assert all(not reduce_row(add(d, Z, -1), shared) for d in free)
    print(
        "Expanded graph, 826 intervals. Fixed separately 814, with shared prices 818."
    )
    print("Shared rank 227. Both independent shifts keep all new readers fixed.")

    old = {str(k): p for k, p in TEST["extra"](panels[2])}
    records = READ["archive"](
        "marks", "d73dbb50af4aaab50411071d5dc321ef5cb6943ebb35a9089dc849e9f781186b"
    )
    assert old.keys() == {"0", "5", "14"} and records.keys() == {"0", "1"}
    for mode, tests in records.items():
        for key, reference in old.items():
            check(READ["panel"](tests[key], reference, mode == "1", key), key, None)
    print(
        "Three local ratios, transfer and last-payment control on five purchases at both priorities."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
