"""What enters the additional past of 23's six readings? See INGRESS.md."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "trit.py"))
W = T["W"]


def past(arcs, event):
    result = set()
    todo = [event]
    while todo:
        event = todo.pop()
        if event not in result:
            result.add(event)
            todo.extend(arcs[event])
    return result


def measure(r):
    words, _ = r.report()
    books = T["P"]["decode"](words, r.rev)
    arcs = T["predecessors"](books)
    first = past(arcs, (23, 33))
    last = past(arcs, (23, 38))
    assert first < last
    delta = last - first
    assert len(delta) == 42
    domain = (19, 8, 21, 38, 23, 10, 3, 40)
    assert tuple(Counter(u for u, _ in first)[s] for s in domain) == (
        10,
        29,
        52,
        55,
        33,
        12,
        11,
        8,
    )
    assert tuple(Counter(u for u, _ in last)[s] for s in domain) == (
        10,
        36,
        61,
        64,
        38,
        18,
        17,
        8,
    )
    contacts = {(p, q) for q, row in arcs.items() for p in row if p[0] != q[0]}
    incoming = {(p, q) for p, q in contacts if p not in delta and q in delta}
    outgoing = {(p, q) for p, q in contacts if p in delta and q not in delta}
    assert incoming == {((23, 29), (10, 13))}
    assert outgoing == {((8, 33), (19, 11))}
    assert sum(p in delta and q in delta for p, q in contacts) == 17
    collectors = Counter(u for u, i in delta if books[u][i - 1] == 0)
    assert collectors == {21: 2, 38: 2, 10: 1, 3: 1}
    change = Counter()
    for u, i in delta:
        change[u] += 1 if books[u][i - 1] > 0 else -1
    assert tuple(change[u] for u in domain) == (0, -1, -3, -3, 1, 0, 0, 0)
    assert books[23][31:38] == [-40, 38, -10, 38, -38] + (
        [38, 10] if r.rev else [10, 38]
    )
    # Extend to the first influx from either endpoint. Moving the left
    # boundary back one entry also adds a payment from the exterior pair.
    right = 40 if r.rev else 41

    def external(start, end):
        added = past(arcs, (23, end)) - past(arcs, (23, start))
        return {(p, q) for p, q in contacts if q in added and p[0] in (19, 40)}

    assert not external(33, right)
    assert external(32, 38) == {((19, 10), (8, 27 + int(r.rev)))}
    assert external(33, right + 1) == {((40, 14), (23, right + 1))}


def check():
    data = W["R"]["read"](HERE / "warning.json.gz", W["DIGEST"])
    assert [k for k, *_ in data] == [[rev, 0, 0, 1, 113, 118] for rev in (False, True)]
    for cfg, o, *cases in data:
        seen = set()
        for (a, n, b, m), words, raw in cases:
            if (a, b) != (21, 38) or n != m or n < 40:
                continue
            r = W["Replay"](o, cfg[0], a, n, b, m).finish()
            assert r.report() == (words, raw)
            measure(r)
            seen.add(n)
        assert seen == {40, 60, 80}
        # At 60 each the entire comparison including the two failing
        # controls occurs before either donor underfills a visit.
        r = W["Replay"](o, cfg[0], 21, 60, 38, 60)
        while len(r.words[23]) < 42:
            assert any(r.stock.values())
            r.step()
        assert all(r.full.values())
        measure(r)
    print(
        "42 new signed entries, 17 internal payments, one in, one out and six collector issues. Both edge controls passed."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
