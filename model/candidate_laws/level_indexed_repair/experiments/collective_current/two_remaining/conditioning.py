"""Two changes of timing assumptions and one change of reader placement."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "prefix.py"))
U, V, R, D = (P[key] for key in ("CENTRE", "RELAY", "R", "D"))
dispatch_number = run_path(str(HERE / "exchange.py"))["dispatch_number"]


def ancestors(edges, panel):
    """Last included intake along each book. Paths stay inside this panel."""
    end = dict.fromkeys(panel, -1)
    end[U] = 39
    while True:
        previous = end.copy()
        for (u, i), (v, j) in edges.values():
            if j <= end[v]:
                end[u] = max(i, end[u])
        if end == previous:
            return end


def dates_for(pages, rows, past):
    panel = R["region"](U, 4)
    books = {u: R["Ledger"](u, pages[str(u)]) for u in panel}
    words, edges, _ = D["tickets"](pages, books, panel)
    # The cut is a test of the available constraints. Dates outside it have
    # no physical interpretation, even if an array contains padding there.
    end = ancestors(edges, panel) if past else {u: len(books[u].blocks)-1 for u in panel}
    dates, kinds = {}, {}
    for u, row in zip(sorted(panel), rows, strict=True):
        assert len(row) == len(books[u].blocks)
        raw = bytes.fromhex(pages[str(u)])
        cursor = next(i for i, b in enumerate(raw) if b >= 3)
        assert cursor in (0, 3) and max(raw) < 6
        stock = 4 - cursor
        for i in range(end[u] + 1):
            t = row[i]
            assert type(t) is int and (not i or t > row[i - 1])
            dates[u, i] = t
            word = words[u, i]
            _, received, issued = word
            assert raw[cursor:cursor + len(received + issued)] == received + issued
            cursor += len(received + issued)
            stock += len(received) - len(issued)
            assert stock >= 1
            kinds[u, i] = word if past else (word, stock)
    lags = {}
    count = 0
    for a, b in edges.values():
        if b in dates:
            lag = dates[b] - dates[a]
            assert lag > 0 and lags.setdefault((kinds[a], kinds[b]), lag) == lag
            count += 1
    return tuple(dates[U, j] for j in range(40)), count


def conditioning():
    data = json.loads(gzip.decompress((HERE / "conditioning.json.gz").read_bytes()))
    records = P["read"]()
    pair = [records[False, j, j] for j in (0, 1)]
    for name in ("units_left", "causal_past"):
        (left, n), (right, m) = [
            dates_for(pages, row, name == "causal_past")
            for pages, row in zip(pair, data[name], strict=True)
        ]
        assert left == right
        yield name, n, m, left[1] - left[0], left[39] - left[25]


def contacts(word, at, peer, flip):
    sides = R["neighbours"](at)
    peers = sorted((k for k in sides if k >= 0), reverse=flip)
    send, take = sides.index(peer), 3 + peers.index(peer)
    return ([i for i, b in enumerate(word) if b == send],
            [i for i, b in enumerate(word) if b == take])


def marks(word):
    n = 0
    result = []
    for b in word:
        assert b < 6
        n += b >= 3
        result.append(n)
    return result


def compare(pages, front, flip):
    """All direct tickets both ways. Examine qualifying requests from U."""
    u, v = (bytes.fromhex(pages[str(h)]) for h in (U, V))
    x, y = (front[str(h)] for h in (U, V))
    cu, cv = marks(u), marks(v)
    ui, ur = contacts(u, U, V, flip)
    vi, vr = contacts(v, V, U, flip)
    for book, stamps in ((cu, x), (cv, y)):
        assert book[-1] == len(stamps) and stamps == sorted(stamps)
    for a, b in zip(ui, vr, strict=True):
        assert y[cv[b]-1] == cu[a]
    for a, b in zip(vi, ur, strict=True):
        assert x[cu[b]-1] == cv[a]
    for i, (start, end) in enumerate(zip(ur, ur[1:]), 1):
        # The receiver paid V exactly once between replies, in the first
        # dispatch after start. This selection uses only its own book.
        sent = [j for j, pos in enumerate(ui) if start < pos < end]
        if len(sent) != 1:
            continue
        j, = sent
        first = next(k for k in range(start+1, end) if u[k] < 3)
        if ui[j] >= first + 3 or max(u[first:ui[j]+1]) >= 3:
            continue
        delta = x[cu[end]-1] - x[cu[start]-1]
        assert vi[i-1] < vr[j] < vi[i]
        number = dispatch_number(v[vr[j]:vi[i]+1])
        assert number <= delta <= (3 if number == 1 else 4)
        yield i+1, delta, number


def reports(controls):
    path = HERE / ("stamps_controls.json.gz" if controls else "stamps.json.gz")
    rows = json.loads(gzip.decompress(path.read_bytes()))
    runs = P["read"](controls)
    assert len(rows) == len(runs)
    assert {(f, i, j) for f, i, j, _, _ in rows} == set(runs)
    for flip, i, j, front, hashes in rows:
        assert len(hashes) == 2 and all(len(bytes.fromhex(t)) == 32 for t in hashes)
        pages = runs[flip, i, j]
        observations = list(compare(pages, front, flip))
        number, = [n for ticket, _, n in observations if ticket == 35]
        assert (number == 1) == P["immediate"](pages, flip)
        yield (flip, i, j), front[str(U)], observations


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(list(conditioning()))
    for controls in (False, True):
        sample = list(reports(controls))
        print(Counter((d, n) for _, _, rows in sample for _, d, n in rows))
        print(Counter((d, n) for _, _, rows in sample for i, d, n in rows if i == 35))
