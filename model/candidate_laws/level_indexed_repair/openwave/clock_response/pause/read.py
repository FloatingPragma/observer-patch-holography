"""P's records, matched branch books and independently reconstructed purchases."""

from gzip import decompress
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
TURN = (
    HERE.parents[2]
    / "experiments/particle_identification/joint"
    / "field_probe_x/reversible_command/continuation/lattice/same_clock/peer"
    / "two_returns/orbit/source/turn"
)
ORIGINAL = "db15d2ee873b08ef87dbe59f1fcd4929b2dc371bce4ee53d2af42920b5eafdfb"
DATA = HERE / "books.json.gz"
TRIALS = tuple(product(range(3), range(3), range(9)))


def load(path, digest):
    data = decompress(path.read_bytes())
    assert sha256(data).hexdigest() == digest
    return json.loads(data)


def cut(panel, key, run):
    p, h, _, s, x, _, _ = panel["sites"]
    chart = panel["chart"]

    def mark(u, v):
        return 3 + chart[str(u)][1].index(v)

    pw, hw, sw, xw = [
        bytes.fromhex(run["record"]["words"][str(u)]) for u in (p, h, s, x)
    ]
    active = int(key[-1])
    first = 32 if active else 24
    q = last = 0
    jumps = []
    for c, z in zip((c for c in hw if c >= 3), run["marks"]["X"][1], strict=True):
        q += c == mark(h, p)
        if z > last and first < q <= first + 104:
            assert c == mark(h, p)
            jumps.append((q, z))
        last = z
    assert len(jumps) == 13
    q, m = jumps[-1]
    t = q - 1 - 8 * active
    groups = [
        list(v) for payin, v in groupby(enumerate(pw), lambda z: z[1] >= 3) if payin
    ]
    assert t > 116 and mark(p, s) in [c for _, c in groups[t - 1]]
    pw = pw[: groups[t - 1][-1][0] + 1]
    assert pw.count(mark(p, h)) == t
    assert pw.count(chart[str(p)][0].index(h)) == q - 1
    # H has completed its t-th issuing triple at this intake.
    triple_end = [i for i, c in enumerate(hw) if c < 3][3 * t - 1]
    prefix = hw[:triple_end+1]
    assert prefix.count(mark(h,p)) == q - 1
    assert prefix.count(chart[str(h)][0].index(p)) == t
    # H has paid t triples to P and its two other neighbours. The
    # matched P deposits alone cover the longest pause and readout.
    assert 321 + q - 1 - 3 * t >= 1 + 3 * (8 + 9)
    first = p == 662994
    j = pw.count(mark(p, s))
    sw = sw[
        : [i for i, c in enumerate(sw) if c == int(not first)][j - 1]
        + 1
        + int(not first)
    ]
    xw = xw[: [i for i, c in enumerate(xw) if c == mark(x, s)][m - 1] + 2]
    assert sw.endswith(bytes([3, 4, 2, 0] if first else [3, 4, 1, 2])) and xw.endswith(
        bytes([3, 1])
    )
    words = {p: pw, s: sw, x: xw}
    for u, v in ((p, s), (s, p), (x, s), (s, x)):
        assert words[u].count(chart[str(u)][0].index(v)) == words[v].count(mark(v, u))
    assert sw.count(mark(s, p)) == q - 1 and xw.count(mark(x, s)) == m

    def net(w):
        return 2 * sum(c >= 3 for c in w) - len(w)

    assert net(sw) + (key[1] == "S") == net(xw) + (key[1] == "X") == 0
    return t, words, 321 + net(pw)


def check(panel, key, run, rows):
    from itertools import combinations

    p, h, _, s, x, _, _ = panel["sites"]
    t, words, balance = cut(panel, key, run)
    chart = panel["chart"]

    def mark(u, v):
        return 3 + chart[str(u)][1].index(v)

    def simulate(a, b, length):
        events = {}
        hand = {u: sum(c < 3 for c in w) % 3 for u, w in words.items()}
        hand[h] = 0
        spare = {s: a, x: b}

        def pay(u, n):
            for _ in range(n):
                d = hand[u]
                events.setdefault(str(u), bytearray()).append(d)
                hand[u] = (d + 1) % 3
                v = chart[str(u)][0][d]
                if v != -1:
                    events.setdefault(str(v), bytearray()).append(mark(v, u))
                    if v in spare:
                        spare[v] += 1

        def pair():
            for u in (x, s):
                n = min(3, spare[u])
                spare[u] -= n
                pay(u, n)

        def read():
            out = {u: w.hex() for u, w in events.items()}
            events.clear()
            return out

        for _ in range(4):
            pair()
        assert not any(spare.values())
        for _ in range(length):
            pay(h, 3)
            pair()
        before = read()
        count = bytes.fromhex(before.get(str(p), "")).count(mark(p, s))
        bill = 361 - balance - length - count
        hold = spare.copy()
        pay(p, 360)
        purchase = read()
        spare = hold
        for _ in range(8):
            pay(h, 3)
            spare[s] += 1
            pair()
        pay(h, 3)
        return [before, bill, purchase, read()]

    ref = {}
    page = {}
    for (a, b, length), row in zip(TRIALS, rows, strict=True):
        assert row == simulate(a, b, length)
        before, bill, _, probe = row
        saved = 361 - balance - length - bill
        j = a + 3 * b
        assert saved == int(j in ({8} if p == 662994 else {2, 5, 7, 8}))
        page[a, b, length] = (before.get(str(p), ""), bill)
        blocks = bytes.fromhex(probe[str(p)]).split(bytes([mark(p, h)]))
        assert len(blocks) == 10 and not blocks[0] and not blocks[-1]
        assert all(w in (b"", bytes([mark(p, s)])) for w in blocks)
        answer = "".join(str(len(w)) for w in blocks[1:-1])
        assert ref.setdefault(j % 8, answer) == answer
    for length in range(9):
        positive = 2 if p == 662994 else 0
        assert page[1, positive, length][1] - page[2, positive, length][1] == 1
        assert page[0, 1, length] == page[1, 0, length] == page[0, 0, length]
    assert len(set(ref.values())) == 8
    assert ref[0] == ("00100101" if p == 662994 else "01001001")

    def separates(selected):
        return len({tuple(w[i] for i in selected) for w in ref.values()}) == 8

    assert not any(separates(c) for c in combinations(range(8), 3))
    assert separates(range(int(p != 662994), 8, 2))
    assert min(k for k in range(9) if separates(range(k))) == (7 if p == 662994 else 8)
    return [ref[j] for j in range(8)]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    old = load(TURN / "books.json.gz", ORIGINAL)
    new = load(DATA, "458fa43d72a5320310530fa46d21ed034e11c4c8671e3071bfa53b1b889a85ad")
    assert len(new) == 32 and len(old) == 2
    results = {}
    for p, k, rows in new:
        (panel,) = [u for u in old if u["sites"][0] == p]
        assert (p, k) not in results
        results[p, k] = check(panel, k, panel["runs"][k], rows)
    for panel in old:
        p = panel["sites"][0]
        (cols,) = {tuple(results[p, k]) for k in panel["runs"]}
        print(p, *cols)
    print(len(results) * len(TRIALS), "interventions and purchases")
