"""Count signed payments across the registered diamonds before decoding any answer."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "intervals.py"))["base"]
STARTS = (629, 630, 633, 634, 635)


def cone(node, edges):
    seen, todo = {node}, [node]
    while todo:
        fresh = set(edges[todo.pop()]) - seen
        seen.update(fresh)
        todo.extend(fresh)
    return seen


def boundary(rows, sent, heard, dag):
    forward, backward, acyclic = dag
    assert acyclic
    (end,) = [j for j, r in enumerate(rows) if r[0] == 51 and r[2] == 1747 and r[3] >= 3]
    past = cone(end, backward)
    for n in STARTS:
        start = heard[15, 2, n]
        assert rows[start][0] == 30
        inside = past & cone(start, forward)
        assert {start, end} <= inside and {rows[j][0] for j in inside} == {30, 51}
        # A unique next event at every step certifies that this interval is totally ordered.
        remaining = inside.copy()
        while remaining:
            (first,) = [i for i in remaining if not remaining.intersection(backward[i])]
            remaining.remove(first)
        entered = [t for t, j in heard.items() if j in inside and sent[t] not in inside]
        left = [t for t, j in sent.items() if j in inside and heard.get(t) not in inside]
        assert all(t in heard for t in left)
        yield n, len(entered), len(left)


def free_prefix(asked, free):
    """Exact finite prefix containing every predecessor and the paired ticket at each end."""
    rows, _, _, sent, hit, (_, backward, acyclic), _ = LAB.incidence(asked, free)
    assert acyclic and len(rows) == 189533
    (end,) = [i for i, r in enumerate(rows) if r[0] == 51 and r[2] == 1747 and r[3] >= 3]
    keep, todo = {end}, [end]
    while todo:
        i = todo.pop()
        t = rows[i][4]
        earlier = set(backward[i]) | {sent[t]}
        if t in hit:
            earlier.add(hit[t])
        extra = earlier - keep
        todo.extend(extra)
        keep.update(extra)
    counts = Counter(rows[i][0] for i in keep)
    assert sum(counts.values()) == 10
    return {h: free[h][:c] for h, c in counts.items()}


def audit(fresh):
    root = HERE.parent
    base = LAB.load(root.parents[1] / "books.json.gz")
    old = LAB.load(root.parent / "books.json.gz")
    raw = LAB.load(root / ("held.json.gz" if fresh else "recall.json.gz"))
    sites = {int(h): site for h, site in base["sites"].items()}
    pooled = defaultdict(Counter)
    reference, free = None, None
    for location, trials in raw["trials"].items():
        first = LAB.book(base["modes"]["location"]["runs"][location]["words"])
        opening = LAB.after_source(sites, LAB.join(first, LAB.book(old[location]["second"])))
        relay = LAB.book(old[location]["trials"]["true"]["relay"])
        for q, test in trials.items():
            asked_words = LAB.join(relay, LAB.book(test["ask"]))
            arms = {k: LAB.book(v) for k, v in test["arms"].items()}
            if fresh:
                asked = LAB.after_source(opening, asked_words)
                if reference is None:
                    reference, free = asked, free_prefix(asked, LAB.book(raw["free"]))
                assert asked == reference
                arms["free"] = free
            for arm, response in arms.items():
                r, _, _, sent, hit, dag, _ = LAB.incidence(opening, LAB.join(asked_words, response))
                for n, entered, left in boundary(r, sent, hit, dag):
                    if n == STARTS[-1]:
                        # Decode only after counting the crossing tickets from the two paid endpoints.
                        w = int(response.get(51, b"") == bytes.fromhex("fd f8 fb"))
                        assert (entered, left) == (1 + int(q) % 2 + w, 2 + w)
                        pooled[arm][entered] += 1
    return {k: tuple(c[i] for i in (1, 2, 3)) for k, c in pooled.items()}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    initial, held = audit(False), audit(True)
    assert initial == {"00": (12, 0, 12), "01": (0, 24, 0),
                       "10": (6, 12, 6), "11": (6, 12, 6)}
    assert held == {"last": (12, 0, 12), "one": (3, 18, 3),
                    "circuit": (6, 12, 6), "free": (12, 12, 0)}
    print("Incoming crossing counts 1, 2, 3; initial:", initial, "held:", held)
