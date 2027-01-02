"""Two repeated transfers and a seven-level realization. See RECIPROCAL_SECTORS.md."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "first_response.py"))
X, Y = 5873, 6118


def transfers(paths, links, book):
    panels = F["load"](
        "relay_pair.json.gz", run_path(str(HERE / "relay_pair.py"))["DIGEST"]
    )
    assert len(panels) == 2
    for rev, panel in enumerate(panels):
        trials = {h: {u: (bytes.fromhex(w), t) for u, w, t in obs} for h, obs in panel}
        assert len(trials) == 43
        for h, s, r, upstream, j in ((4941, X, Y, 5632, 1), (5636, Y, X, 5877, 2)):
            p = paths[h]
            a = [i for i, u in enumerate(p) if u == s]
            b = [i for i, u in enumerate(p) if u == r]
            assert a[0] and b[0] and len(a) == 5 and len(b) == 4
            assert (a[0] + 1, a[3] + 1) == (b[0], b[j])
            w, t = trials[h][s]
            v, q = trials[h][r]
            assert len(t) == 5 and len(w) == 10 and len(q) == 4 and len(v) == 8
            for u, word, packets, d, payer in ((s, w, t, 3, upstream), (r, v, q, j, s)):
                assert len(packets[0]) == 14 and packets[0] == packets[d]
                assert packets[0][0] == payer
                slots = sorted(links[u], reverse=bool(rev))
                assert word[0] == word[2 * d] == 251 + slots.index(payer)
            assert w[1] == w[7] == 248 + links[s].index(r)
            first = sum(book[s][3:]) + 1
            other = sum(book[r][3:]) + 1
            assert (first + 3) % 3 == first % 3 and (other + j) % 3 != other % 3
            if not rev:
                print(h, s, (first, first + 3), r, (other, other + j))


def realization(paths, sink, links, hand, book):
    assert [sum(book[u][3:]) for u in (X, Y)] == [98, 69]
    assert (hand[Y] + sum(book[Y][:3])) % 3 == 0
    assert links[Y] == [X, 6369, 5877]

    def cost(u, v):
        if u == X:
            return 4
        if u == Y:
            return 6 if v == 5877 else 9
        return 12

    total = {X: 0, Y: 0}
    for h, p in paths.items():
        assert h == p[0]
        starts = {}
        counts = {X: 0, Y: 0}
        t = 0
        for i, u in enumerate(p):
            if i and u in counts:
                start = starts.setdefault(u, t)
                labels = (0, 1, 2) if u == X else (0, 1, 2, 2)
                assert labels[(t - start) % len(labels)] == counts[u] % 3
                counts[u] += 1
                total[u] += 1
            v = p[i + 1] if i + 1 < len(p) else sink
            t += cost(u, v)
    assert total == {X: 125, Y: 89}
    print("Seven levels at", total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    sink, links, hand, book, paths, _ = F["inputs"]()
    transfers(paths, links, book)
    realization(paths, sink, links, hand, book)
