"""Two consecutive full visits to the same ear, read from the two local books."""
from collections import Counter
from pathlib import Path
from runpy import run_path

L = run_path(str(Path(__file__).with_name("ledger.py")))
D = L["D"]


def contacts(graph, word, a, b):
    outgoing, incoming = graph[str(a)]
    dest, slot = outgoing.index(b), 3+incoming.index(b)
    r = d = rank = 0
    arrivals, sent = [], []
    for c in word[a]:
        if c >= 3:
            r += 1
            rank = 0
            if c == slot:
                arrivals.append((r, len(sent)))
        else:
            d += 1
            rank += 1
            if c == dest:
                sent.append((r, d, rank))
    return arrivals, sent


def check():
    data = D["READ"]["read"](D["HERE"] / "returns.json.gz",
           "1e7f4d0c88db52911e57f8c2d96a85abbcf36e1e51a7d2efdc03b4bc858d9d23")
    stats = Counter()
    for name, panel in data.items():
        x, y = next(p for p in D["PAIRS"] if str(p[0]) in name)
        for prep in panel["runs"].values():
            for trial in prep["free"].values():
                word = L["signed"](trial)
                xi, xo = contacts(panel["graph"], word, x, y)
                yi, yo = contacts(panel["graph"], word, y, x)
                assert len(xo) == len(yi) and len(yo) == len(xi)
                old = [sum(c >= 3 for c in bytes(start) + L["signed"](prep).get(u, b""))
                       for start, u in zip(panel["initial"], (x, y), strict=True)]
                seen = trial["marks"][1][old[1]:]
                bursts = 0
                for j, (a, b) in enumerate(zip(xo, xo[1:])):
                    (first, k), (second, h) = yi[j:j+2]
                    if a[0] == b[0]:
                        bursts += 1
                        assert (a[2], b[2]) == (3, 6)
                        assert (a[1], b[1]) == ((9, 12) if x == D["PAIRS"][0][0] else (6, 9))
                        assert seen[first-1] == seen[second-1] == old[0]+a[0]
                        assert k == h < len(yo) and yo[k][0] >= second
                        assert xi[k][0] > a[0]
                        stats["same"] += 1
                    else:
                        stats["changed"] += 1
                        stats["separate"] += k < h
                assert bursts == 1
    assert stats == dict(same=1584, changed=8232, separate=5446)
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
