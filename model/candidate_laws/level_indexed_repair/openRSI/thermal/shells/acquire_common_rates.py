"""Compare every two-receipt chain of the single-launch comparison to the native law."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A, B = 5170, 4720


def selection(links, hand, counts, sink):
    doors = {u: (hand[u] + sum(row[:3])) % 3 for u, row in counts.items()}
    result = {}
    for h in links:
        if h in (A, B):
            continue
        nexts = {}
        route = []
        v = h
        while v != sink:
            route.append(v)
            idx = nexts.get(v, doors[v])
            nexts[v] = (idx + 1) % 3
            v = links[v][idx]
        if route.count(A) >= 2 and route.count(B) >= 2:
            result[h] = route
    return result


def capture():
    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    law = run_path(str(HERE / "radial.py"))
    match = run_path(str(HERE / "acquire_843.py"))["payment_chain"]
    sink, links, hand, _, _ = law["read"]()
    same, books, _ = law["pair_data"]()
    assert links == same
    joint = {732: 8192, 2124: 8192}

    law["audit"](links, hand, sink, books[2], joint)
    predicted = selection(links, hand, books[2], sink)
    assert len(predicted) == 520
    assert sum(map(len, predicted.values())) == 229132
    for rev in (False, True):
        op = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert op.sink == sink and op.bea == 5
        assert all(
            list(op.near[u]) == links[u] and hand[u] == op.hand[u] for u in links
        )
        for back in (False, True):
            base = Settlement(op)
            base.advance(reverse=back)
            assert base.settled and not len(base.tape)
            base = reserve(base, joint)
            advance_reserved(base, joint, reverse=back)
            assert all(
                list(base.sent[u]) == books[2][u][:3]
                and int(base.credit[u]) == sum(books[2][u][3:])
                for u in links
            )
            assert base.settled and all(base.stock[u] == 1 for u in links)
            before = base.credit + base.debit
            for j, (home, route) in enumerate(predicted.items(), 1):
                lab = reserve(base, [home])
                advance_reserved(lab, [home], reverse=back)
                assert lab.settled and not lab.remaining
                assert match(lab, before, home) == route
                if j % 130 == 0:
                    print("Priority, traversal, releases", rev, back, j, flush=True)
    return list(predicted.values())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only an absent archive.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    path = HERE / "common_rates.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
