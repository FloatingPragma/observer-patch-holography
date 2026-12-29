"""Reconstruct the dated paid work and face readings using standard Python."""

from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
PI = HERE.parents[6]
PEERS = run_path(str(PI / "photon/path_parity/read.py"))["peers"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def faces_of(ring):
    faces = [ring]
    for v, u in pairwise((*ring, ring[0])):
        f = [u, v]
        for _ in range(4):
            p = PEERS(f[-1])
            f.append(p[(p.index(f[-2]) + 1) % 3])
        faces.append(tuple(f))
    for f in faces:
        for i, u in enumerate(f):
            p = PEERS(u)
            assert (p.index(f[(i + 1) % 6]) - p.index(f[i - 1])) % 3 == 1
    return faces


def run(seed, data, w):
    route = [int(t[0]) for t in w]
    k = 10 if seed == 1477 else 8
    faces = faces_of(tuple(route[k : k + 6]))
    assert route[k] == route[k + 6]
    if seed == 1480:
        held = tuple(route[776:782])
        assert route[776] == route[782]
        faces_of(held)
    s = int(w[331][0]) if seed == 1480 else None
    d = int(w[348][1]) if seed == 1480 else None
    fields = {}
    total = 0
    for key, cut in data["cuts"].items():
        ix = int(key)
        assert cut["receipt"] == w[ix - 1] and int(cut["receipt"][1]) == route[ix]
        books = {int(u): bytearray.fromhex(raw) for u, raw in data["prior"].items()}
        for u, v, paid, received, a, b in w[:ix]:
            if int(u) in books:
                books[int(u)].append(paid)
            if v is not None and int(v) in books:
                books[int(v)].append(received)

        def counts(u):
            book = books[u]
            n = sum(word % 8 < 3 for word in book)
            return n, len(book) - n

        def price(u, grant):
            n, r = counts(u)
            return 4 + r - n + grant >= 2

        def check(ticket, u):
            payer, payee, word, r, issue, credit = ticket
            assert int(payer) == u and word % 8 < 3
            outgoing = data["charts"][payer][0]
            assert outgoing[word % 8] == payee
            book = books[u]
            # Independent reconstruction of the mask and next door.
            previous = next(w % 8 for w in reversed(book) if w % 8 < 3)
            assert word % 8 == (previous + 1) % 3
            mask = (
                (1 << data["sources"].index(payer)) if payer in data["sources"] else 0
            )
            for b in book:
                mask |= b // 8
            assert word // 8 == mask and counts(u)[0] + 1 == issue
            book.append(word)
            if payee is None:
                assert r is None and credit is None
            else:
                v = int(payee)
                assert r == 8 * mask + 3 + data["charts"][payee][1].index(payer)
                assert counts(v)[1] + 1 == credit
                books[v].append(r)

        if "doors" in cut:
            fs = [held] if seed == 1480 and ix in (776, 782) else faces
            sites = sorted(set().union(*fs))
            doors = {}
            for u, t in zip(sites, cut["doors"], strict=True):
                assert price(u, 1)
                check(t, u)
                doors[u] = t[2] % 8
                total += 1
            to_confirm = [u for u, t in zip(sites, cut["doors"]) if t[1] is None]
            for u, t in zip(to_confirm, cut["confirm"], strict=True):
                assert t[1] is not None and t[2] % 8 == (doors[u] + 1) % 3
                check(t, u)
            vals = []
            for f in fs:
                vals.append(
                    sum(
                        int(PEERS(u).index(f[j - 1]) < doors[u])
                        - int(PEERS(u).index(f[(j + 1) % 6]) < doors[u])
                        for j, u in enumerate(f)
                    )
                )
            fields[ix] = tuple(vals)
        if "jobs" in cut:
            assert ix in (331, 349) and set(cut["jobs"]) == {str(s), str(d)}
            for u in (s, d):
                for grant, t in enumerate(cut["jobs"][str(u)]):
                    assert bool(t) == price(u, grant) == (grant == 1 or u == route[ix])
                    if t:
                        assert t[1] is not None
                        check(t, u)
                        # Independent matched copies for each bid at each endpoint.
                        books[u].pop()
                        books[int(t[1])].pop()

    def diff(a, b):
        return tuple(x - y for x, y in zip(fields[b], fields[a], strict=True))

    assert diff(k, k + 6) == (-6, 1, 1, 1, 1, 1, 1)

    def report(a, b):
        t, z = w[a - 1], w[b - 1]
        print(
            seed,
            "tail",
            a,
            b,
            "receipt dates",
            t[5],
            z[5],
            "faces",
            fields[a],
            fields[b],
        )

    report(k, k + 6)
    # Independently compare the changes to the actual directed currents.
    for i, j in pairwise(sorted(fields)):
        if len(fields[i]) != 7 or len(fields[j]) != 7:
            continue
        edges = Counter(pairwise(route[i : j + 1]))
        assert diff(i, j) == tuple(
            sum(edges[b, a] - edges[a, b] for a, b in pairwise((*f, f[0])))
            for f in faces
        )
    if seed == 1477:
        closed = [i for i in range(len(route) - 6) if route[i] == route[i + 6]]
        assert closed == [10, 24]
        echo = Counter(pairwise(route[24:31]))
        assert all(n == echo[v, u] for (u, v), n in echo.items())
        assert (
            fields[24]
            == fields[25]
            == fields[27]
            == fields[29]
            == fields[30]
            == (-1, -6, 2, 3, -4, 0, 2)
        )
        for i in (24, 26, 28):
            assert w[i][1] == w[24][1] and w[i][5] == 1646 + (i - 24) // 2
        assert not set(route[24:31]) & set().union(*faces)
        print(
            "Natural matched six-payment echo at local receipts 1638→1639. Seven faces steady; central spatial curl −3 on three delivered credits."
        )
    else:
        assert diff(776, 782) == (-6,)
        names, _, _, coefficients = run_path(
            str(PI / "families/face_returns/bounded_charge/profile.py")
        )["study"]()
        compact = (639, 720, 807, 718, 637, 560)
        assert tuple(2 * names[u // 2] + u % 2 for u in compact) == held
        assert len(set().union(*coefficients.values())) == 62
        assert all(not coefficients[u] for u in compact)

        report(776, 782)
        # Full physical-chart shortest distance, irrespective of the simulation collar.
        layer = {s}
        seen = {s}
        for n, next_u in enumerate(route[332:350], 1):
            layer = {v for u in layer for v in PEERS(u)} - seen
            assert next_u in layer
            seen.update(layer)
        assert n == 18 and d in layer and w[331][4] == 806 and w[348][5] == 1380
        print(
            "Identical last surplus on an 18-contact shortest route: matched endpoint prices (0,1)→(1,0) at source receipt 803 and destination receipt 1380."
        )
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    a = load(HERE / "books.json.gz")
    assert set(a) == {"1477", "1480"}
    samples = (
        load(PI / "joint/pair_line/return_scan/natural/books.json.gz")["202"],
        load(HERE.parents[3] / "unprepared/seeds202.json.gz")["1480"],
    )
    total = sum(
        run(seed, a[str(seed)], sample["lastWalk"])
        for seed, sample in zip((1477, 1480), samples)
    )
    assert total == 372
    assert (
        sum(len(c.get("confirm", [])) for d in a.values() for c in d["cuts"].values())
        == 12
    )
    print(total, "funded door probes validated, plus 8 independent endpoint offers.")
