"""Score the five questions on local buyer records. Verify both releases separately."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
D, Q = R["D"], R["Q"]
TURN = {0: 0, 1: 4, 2: 7, 4: 2, 7: 1}
DIGEST = "89ce4dff41f5d80cb257fc2bcac648ba1640859f3c20b0a0d20f7f7db1a85a48"


def observe(setting, prefix):
    """Only the requested setting and the buyer's entries through receipt three."""
    return (-1 if setting in (1, 4) else 1) * R["observe"](prefix)


def trial(chart, parent, root, cells, config, setting):
    words = {u: bytearray() for u in chart}
    stock, hand, mask = (dict.fromkeys(chart, 0) for _ in range(3))
    for c, cfg in zip(cells, config, strict=True):
        quiet, _ = R["BASE"]["replay"](chart, c, cfg, 0, 0)
        for k, (target, _, _) in D["template"]().items():
            u = c[k]
            words[u].extend(quiet[k])
            issues = sum(byte % 8 < 3 for byte in quiet[k])
            hand[u] = (chart[u][0].index(c[target]) + issues) % 3
            stock[u] = int(k not in ("eu", "g"))
            mask[u] = 7
        mask[c["u"]] = 3 + 4 * cfg[0]
        mask[c["v"]] = 5 + 2 * cfg[1]
    for u, v in parent.items():
        stock[u] = int(u != root)
        hand[u] = chart[u][0].index(v)

    def settle(lane):
        # The service lane only audits delivery. All scoring uses receipts.
        while max(stock.values()) > 1:
            pending = defaultdict(list)
            for u in words:
                if u % 2 != lane:
                    continue
                for _ in range(min(stock[u] - 1, 3)):
                    k = hand[u]
                    v = chart[u][0][k]
                    words[u].append(8 * mask[u] + k)
                    hand[u] = (k + 1) % 3
                    stock[u] -= 1
                    pending[v].append((chart[v][1].index(u), mask[u]))
            for v, arrivals in pending.items():
                for slot, payload in sorted(arrivals):
                    words[v].append(8 * payload + 3 + slot)
                    stock[v] += 1
                    mask[v] |= payload
            lane ^= 1
        # Two further quiet half-services leave this next lane unchanged.
        return lane

    for j in (0, 2):
        stock[cells[j]["u"]] += 2
    lane = settle(0)
    before = words[root].hex()
    for c, bit in zip(cells, Q["bits"](setting), strict=True):
        stock[c["uv"[bit]]] += 2
    settle(lane)
    return before, {str(u): w.hex() for u, w in words.items() if w}


def witnessed(lab, data):
    assert data["mount"] == lab["mount"]
    root = lab["root"]
    assert len(data["prefixes"]) == 40 and len(data["records"]) == 200
    assert data["extra"].keys().isdisjoint(lab["chart"])
    chart = {int(u): v for u, v in (lab["chart"] | data["extra"]).items()}
    parent = {int(u): v for u, v in lab["parent"].items()}
    cells = lab["cells"]
    carriers = {c[k] for c in cells for k in ("u", "v")}
    for c in cells:
        for k in ("u", "v"):
            # Before either issues, the pair's only direct carrier contact is mutual.
            assert carriers.intersection(chart[c[k]][0]) == {
                c["v" if k == "u" else "u"]
            }
    scores = {}
    for name, config, flip in Q["programs"]():
        if flip or name[0] not in "12567":
            continue
        v, first = map(int, name[:2])
        for s in TURN:
            before, words = trial(chart, parent, root, cells, config, s)
            actual = data["records"][name[:2] + str(s)]
            assert words == actual and data["prefixes"][name[:2]] == before
            word = bytes.fromhex(actual[str(root)])
            assert word[:3].hex() == before
            assert [b % 8 >= 3 for b in word] == [True, True, False, True, False]
            scores[v, first, s] = observe(s, word[:4])
    return scores


def bounds(lab):
    """Joint distribution of actual sign triples and pole under a balanced source."""
    root = lab["root"]
    outgoing, incoming = lab["chart"][str(root)]
    for i, c in enumerate(lab["cells"]):
        for k in ("x", "y"):
            u = c[k]
            while lab["parent"][str(u)] != root:
                u = lab["parent"][str(u)]
            assert u == outgoing[i]

    best = {}
    for i, s in product(TURN, range(8)):
        counts = defaultdict(Counter)
        for sign in (1, -1):
            for v, first in Q["enroll"](i, sign == -1):
                books = lab["records"][f"{v}{first}0{s}"]
                word = bytes.fromhex(books[str(root)])
                grouped = {}
                for b in word[:4]:
                    if b % 8 >= 3:
                        branch = outgoing.index(incoming[b % 8 - 3])
                        grouped[branch] = -1 if b // 8 == 7 else 1
                triple = tuple(grouped[j] for j in range(3))
                counts[triple][sign] += 1
        assert len(counts) == 8 and {sum(c.values()) for c in counts.values()} == {8}
        # Same conditional accuracy for every triple, including an adaptive branch.
        hits = {c[prod(triple)] for triple, c in counts.items()}
        assert len(hits) == 1
        n = hits.pop()
        best[i, s] = F(max(n, 8 - n), 8)
        assert best[i, s] == 1 if i == s else best[i, s] <= F(3, 4)
    return best


def check():
    # Erosion of the other sign with arbitrary earlier incoming labels.
    for a, b in ((3, 5), (5, 3)):
        for prior, other in product(range(32), repeat=2):
            assert (a | prior | b | other) == (a | prior | 7 | other)
            assert a | prior == a or (a | prior).bit_count() > 2
    rows = R["check"]()
    originals = json.loads(decompress((HERE.parent / "books.json.gz").read_bytes()))
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    records = json.loads(raw)
    a, b, c = (
        witnessed(lab, data) for lab, data in zip(originals, records, strict=True)
    )
    assert a == b == c
    best, second, third = map(bounds, originals)
    assert best == second == third

    values = {}
    for committed in range(8):
        for selected in range(8):
            if selected & ~committed:
                continue
            values[committed, selected] = tuple(
                best[i, selected | (s & ~committed)] for i, s in TURN.items()
            )
    assert len(values) == 27
    optimum = max(sum(v) for v in values.values()) / 5
    assert [k for k, v in values.items() if sum(v) == 5 * optimum] == [(5, 0)]
    assert optimum == F(33, 40)
    assert sum(values[0, 0]) / 5 == F(7, 10)

    for sign in (1, -1):
        uncorrected = 0
        for (i, s), rate in zip(TURN.items(), values[5, 0], strict=True):
            enrolled = list(Q["enroll"](i, sign == -1))
            assert len(enrolled) == 32
            assert sum(a[v, x, s] == sign for v, x in enrolled) == 32 * rate
            raw_sign = -sign if s in (1, 4) else sign
            uncorrected += sum(a[v, x, s] == raw_sign for v, x in enrolled)
            assert all(rows[v, x, 1][s] == sign for v, x in enrolled)
        assert uncorrected == 100
    # Remapping the detector can mimic the products, even outside the enrollments.
    for v, x, s in product(range(8), repeat=3):
        u, j, k = Q["bits"](s)
        q = (u ^ k) + 2 * u + 4 * (u ^ j)
        assert rows[v, x, 1][s] == rows[v, x, 0][q]
    return optimum, values[5, 0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
