"""When do the two readers necessarily know all positive bits?"""

from collections import Counter
from pathlib import Path
from runpy import run_path

P = run_path(str(Path(__file__).with_name("post.py")))


def forest(before, doors, sink):
    done = {sink}
    for h in doors:
        path = set()
        while h not in done:
            assert h not in path
            path.add(h)
            h = doors[h][before[h]]
        done.update(path)


def worst(before, doors, sink, grants, marked, targets):
    # Stop singles at every already marked worker. Count the maximal
    # unmarked prefix in the broader free order of funded issues.
    found = {}
    assert marked and not marked.intersection(targets)
    for base in range(0, 48, 3):
        count = [0] * (sink + 1)
        for h in grants:
            while h != sink and h not in marked:
                count[h] += 1
                assert count[h] <= 3
                h = doors[h][(before[h] + count[h]) % 3]
        reached = {h for h in doors if count[h] < 3}
        assert marked <= reached
        for h in targets:
            if h in reached:
                found.setdefault(h, base + count[h] + 1)
        if len(found) == len(targets):
            return tuple(found[h] for h in targets)
        assert marked < reached
        marked = reached
    raise AssertionError("No proof of delivery within sixteen turns")


def check():
    sites, _, previous, _, ambiguous = P["cases"]()
    targets = P["READERS"]
    load, r = P["load"], P["R"]
    sink = load(r["CUT"] / "books-202-1500.json.gz")["sink"]
    grants = P["boundary"](sites, sink)
    doors = {h: tuple(row["near"]) for h, row in sites.items()}
    assert max(doors) < sink
    assert all(
        len(ns) == 3 and all(j == sink or h in doors[j] for j in ns)
        for h, ns in doors.items()
    )
    seen = {226}
    todo = [226]
    while todo:
        for v in doors[todo.pop()]:
            if v != sink and v not in seen:
                seen.add(v)
                todo.append(v)
    assert seen == set(doors) and len(seen) == 6426
    assert all(sink not in doors[h] for h in targets)

    source = load(r["FRESH"] / "books.json.gz")["1522"]["arms"]
    initials = {
        key: P["F"]["P"]["prepare"](1522, row["source"]) for key, row in source.items()
    }
    counts, hard = Counter(), Counter()
    proofs = {}
    for v, local in previous.items():
        before = initials[v[0]].copy()
        for h, raw in local.items():
            i = int(h)
            for w in bytes.fromhex(raw):
                if w & 7 < 3:
                    assert w & 7 == ((before[i] & 7) + 1) % 3
                    before[i] = w
        before = {i: w & 7 for i, w in before.items()}
        forest(before, doors, sink)
        labels = {
            h: P["label"](h, P["Q"]["first"](sites, local, h)) for h in P["SENDERS"]
        }
        starts = {
            frozenset(h for h, mask in labels.items() if mask & bit) for bit in (1, 2)
        }
        pairs = [
            worst(before, doors, sink, grants, marks, targets)
            for marks in starts
            if marks
        ]
        pair = tuple(max((q[i] for q in pairs), default=0) for i in range(2))
        counts[pair] += 1
        if v in ambiguous:
            hard[pair] += 1
        proofs[v] = pair
    assert len(proofs) == sum(counts.values()) == 640
    assert counts[0, 0] == 338
    assert hard == {
        (0, 0): 15,
        (1, 5): 14,
        (3, 5): 3,
        (6, 8): 2,
        (4, 5): 2,
        (5, 6): 2,
        (3, 7): 2,
        (3, 2): 2,
        (6, 10): 2,
    }
    assert tuple(max(q[i] for q in proofs.values()) for i in range(2)) == (9, 10)
    assert {v for v, pair in proofs.items() if pair[0] == 9} == {
        (k, 195) for k in ("4/0", "4/3", "5/0", "5/3")
    }
    assert {v for v, pair in proofs.items() if pair[1] == 10} == {
        (k, m) for k in ("6/0", "6/3") for m in (193, 195, 197)
    }
    print("All 640 preparations", counts)
    print("44 requiring extra information", hard)
    print("Positive bits guaranteed by receipt 9 at 226 and 10 at 389")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
