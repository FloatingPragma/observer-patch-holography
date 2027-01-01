"""Reverse the traffic on the same two local books. Compare the native and independent readings."""
from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
R = READ["R"]
N = 85


def schedule(stock, words, advance):
    """Start just after U86. Advance is a payment operation, never a time interval."""
    assert max(stock[u] for u in stock if u not in (7, 16, 18, 33, 35)) <= 4
    batches = []
    books = []
    for active in ((7, 29), (7, 29, 52, 54), (52, 54)):
        start = {u: len(words[u]) for u in (16, 33)}
        for _ in range(N):
            for lane in (0, 1):
                grants = {u: 4-stock[u] for u in active if u % 2 == lane and stock[u] < 4}
                assert all(1 <= q <= 3 for q in grants.values())
                if not batches:
                    grants.update({16: 9*(N+2), 33: 9*(N+2)})
                batches.append(Counter(grants))
                advance(grants)
        books.append({str(u): bytes(words[u][i:]).hex() for u, i in start.items()})
    return batches, books


def verify(books, early):
    # At the cut 16 has just received from 33. Observer 33 has already
    # paid its next triple. Its next intake starts at the next 3.
    credit = []
    for group in books:
        u, v = (bytes.fromhex(group[s]) for s in ("16", "33"))
        assert u.count(5) == v.count(3) == N
        at, bt = 0, 0
        for _ in range(N):
            assert u[at:at+3] == bytes((1, 2, 0))
            end = u.index(5, at+3)
            assert list(u[at+3:end]) in ([], [3], [4], [3, 4])
            at = end+1
            assert v[bt] == 3
            end = bt+1
            while end < len(v) and v[end] >= 3:
                end += 1
            assert list(v[bt+1:end]) in ([], [4], [5], [4, 5])
            assert v[end:end+3] == bytes((2, 0, 1) if early else (1, 2, 0))
            bt = end+3
        assert at == len(u) and bt == len(v)
        credit.append((at-3*N, bt-3*N))
    assert credit == [(255, 219), (255, 255), (211, 255)]
    return credit


def independent():
    old = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(old).hexdigest() == READ["DIGEST"]
    for name, panel in json.loads(old).items():
        READ["paths"](panel)
        for early in (True, False):
            batches, books = R["replay"](panel, early, 48, follow=(522+early, schedule))
            verify(books, early)
            yield name, early, batches, books


def native(rows):
    lab = run_path(str(HERE / "acquire.py"))
    seen = set()
    for mesh, reverse, name, src, _ in lab["BASE"]["S"]["sources"]():
        if name not in lab["SHORT"]:
            continue
        for early in (True, False):
            batches, books = rows[name, early]
            b, cuts, _ = lab["prepare"](src, range(mesh.sink+1), reverse, early,
                                        sum(batches, Counter()))
            start = {u: int(src.credit[u]+src.debit[u]+cuts[str(u)]) for u in (16, 33)}
            for i, grants in enumerate(batches, 1):
                lab["step"](b, grants, limit=1, reverse=reverse)
                if i % (2*N) == 0:
                    group = books[i//(2*N)-1]
                    for u in start:
                        w = b.words(u)
                        assert w[start[u]:].tobytes().hex() == group[str(u)]
                        start[u] = len(w)
            assert not b.remaining
            lab["step"](b, reverse=reverse)
            assert b.settled
            seen.add((name, early, reverse))
            print(name, early, reverse, verify(books, early), flush=True)
    assert len(seen) == 8


def check(*, regenerate=False, record=False):
    rows = {(name, early): (batches, books) for name, early, batches, books in independent()}
    assert len(rows) == 4
    if regenerate:
        native(rows)
    data = {name+("-early" if early else "-late"): value for (name, early), value in rows.items()}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "blocks.json.gz"
    if record:
        assert regenerate
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    return len(rows), 3*N, len(rows)*3*N*2


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit("Use assertions. Options are --native or --record for a new archive.")
    print(check(regenerate=bool(sys.argv[1:]), record=sys.argv[1:] == ["--record"]))
