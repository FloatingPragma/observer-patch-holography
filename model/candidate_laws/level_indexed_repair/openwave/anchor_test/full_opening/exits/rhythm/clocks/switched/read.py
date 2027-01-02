"""Read observer 18 first. Check both predictions against the signed local books."""

from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
X = run_path(str(HERE.parents[2] / "read.py"))
D = X["DOORS"]
V = range(38)
RING = {0, 10, 12, 14, 16, 17, 22, 24}
# x -> (31 receipts at 18, credits at 11, issues at 18, issues at 17).
EXPECTED = {
    15: (176, 696, 648, 720),
    35: (192, 702, 666, 720),
    28: (200, 705, 675, 720),
    31: (240, 720, 720, 720),
}


def archive():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "aaeb7705c675aa7f5d895b0f019ded445b115dc77eb29f2d8dbefab4acbb7cb6"
    )
    return json.loads(raw)


def interior(funded):
    """The 11,18 component after removing funded workers and the collector."""
    area = {11, 18}
    while True:
        boundary = set.union(*(set(D[u]) for u in area)) - area - {38}
        if boundary <= funded:
            return sorted(area)
        area |= boundary - funded


def replay(hand, slots, lane, funded, area, slow=False):
    """Check surplus, hands and signed contacts from the settled preparation."""
    h = hand.copy()
    q = [2199 * int(v in funded) for v in V] + [0]
    words = [bytearray() for v in V]
    returns = []
    for pair in range(733):
        if pair in (12, 252, 492, 732):
            returns.append(tuple((h[v], q[v]) for v in area))
        for _ in range(2):
            incoming = {}
            for u in range(lane, 38, 2):
                if slow and u == 31 and pair % 2:
                    continue
                if u in funded:
                    assert q[u] >= 3
                for _ in range(min(q[u], 3)):
                    d = h[u]
                    v = D[u][d]
                    words[u].append(248 + d)
                    h[u] = (d + 1) % 3
                    q[u] -= 1
                    if v == 38:
                        q[38] += 1
                    else:
                        incoming.setdefault(v, set()).add(u)
            lane ^= 1
            for v, payers in incoming.items():
                q[v] += len(payers)
                words[v].extend(251 + j for j, u in enumerate(slots[v]) if u in payers)
        assert sum(q) == 2199 * len(funded)
    assert len(set(returns)) == 1
    return {str(v): words[v].hex() for v in V}


def blocks(word, marker):
    """Only that worker's book. Include marker 13, exclude marker 733."""
    cuts = [i for i, b in enumerate(word) if b == marker]
    assert len(cuts) == 733
    a, b, c, d = (cuts[j] for j in (12, 252, 492, 732))
    return word[a:b], word[b:c], word[c:d]


def repeated(word, marker):
    one, two, three = blocks(word, marker)
    assert one == two == three
    return one


def measure(slots, pages):
    ref = 251 + slots[18].index(17)
    signal = 251 + slots[18].index(31)
    # First use only named incoming payments from 17 and 31.
    at18 = bytes.fromhex(pages["18"])
    two = bytes(b for b in at18 if b in (ref, signal))
    block = repeated(two, ref)
    h, n = block.count(ref), block.count(signal)
    assert h == 240
    predicted = (3 * (7 * h + n), 3 * (5 * h + 3 * n))

    # Reveal 11, the full book of 18, and the reference sender.
    target = repeated(bytes.fromhex(pages["11"]), 251 + slots[11].index(0))
    receiver = repeated(at18, ref)
    at17 = bytes.fromhex(pages["17"])
    outgoing = bytes(b for b in at17 if b < 251)
    sender = repeated(outgoing, 248 + D[17].index(18))
    a = sum(b >= 251 for b in target)
    b = sum(b < 251 for b in receiver)
    c = len(sender)
    assert (8 * a, 8 * b) == predicted and c == 3 * h
    assert receiver.count(251 + slots[18].index(11)) * 3 == a
    assert target.count(251 + slots[11].index(18)) * 3 == b
    return n, a, b, c


def determinant(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def ranks(table):
    rows = [(a, b, c) for _, a, b, c in table.values()]
    assert all(3 * a - b == 2 * c for a, b, c in rows)
    assert all(a * e != b * d for (a, b, _), (d, e, _) in combinations(rows, 2))
    squares = [(a * a, b * b, c * c) for a, b, c in rows]
    minors = [determinant(triple) for triple in combinations(squares, 3)]
    assert all(minors)
    return minors


def full_totals(hand):
    """Discharge one grant unit at a time, a different legal order."""
    totals = json.loads((HERE / "totals.json").read_text())
    assert len(totals) == 2 and [r[:3] for r in totals[0]] == [r[:3] for r in totals[1]]
    settings = [(u, 2199) for u in EXPECTED] + [(31, 4398)]
    for (x, dose, counts, _), setting in zip(totals[0], settings, strict=True):
        assert (x, dose) == setting
        h = hand.copy()
        out = [0] * 38
        for donor in sorted(RING | {x}):
            for _ in range(dose if donor == x else 2199):
                u = donor
                while u != 38:
                    out[u] += 1
                    assert out[u] <= counts[u]
                    z = h[u]
                    h[u] = (z + 1) % 3
                    u = D[u][z]
        assert out == counts
        print("Cleared", x, dose, "11 credits", out[11], "18 issues", out[18])


def check():
    assert set(D[11]) == {0, 14, 18} and set(D[18]) == {11, 17, 31}
    for u in V:
        assert len(set(D[u])) == len(D[u]) == 3
        assert all(v == 38 or (u in D[v] and u % 2 != v % 2) for v in D[u])
    results = []
    for (flip, cold, panel), direction in zip(archive(), (False, True), strict=True):
        assert flip is direction
        slots, hand, lane = X["initial"](1744, flip, cold)
        assert all(set(slots[u]) & set(V) == set(D[u]) - {38} for u in V)
        if not flip:
            full_totals(hand)
        table = {}
        for (x, pages), setting in zip(panel, EXPECTED, strict=True):
            assert x == setting
            table[x] = measure(slots, pages)
            n, a, b, c = table[x]
            # The same direct payments mark both local cuts.
            for u, marker in [
                (11, 248 + D[11].index(18)),
                (18, 251 + slots[18].index(11)),
            ]:
                word = bytes.fromhex(pages[str(u)])
                ticks = [i for i, k in enumerate(word) if k == marker]
                i, j, k = [ticks[24 + t * (a // 3)] for t in range(3)]
                assert word[i:j] == word[j:k]
                assert sum((z >= 251) == (u == 11) for z in word[i:j]) == (
                    a if u == 11 else b
                )
            # 17's issues repeat. Its complete signed page need not.
            raw17 = blocks(bytes.fromhex(pages["17"]), 248 + D[17].index(18))
            assert len(set(raw17)) == 3
            funded = RING | {x}
            area = interior(funded)
            assert pages == replay(hand, slots, lane, funded, area)
            if x == 31:
                other = replay(hand, slots, lane, funded, area, slow=True)
                assert measure(slots, other) == (120, 675, 585, 720)
            # Change every exterior balance outside the funding ring.
            # Test equality of the complete internal signed pages.
            extra = replay(hand, slots, lane, set(V) - set(area), area)
            assert all(pages[str(u)] == extra[str(u)] for u in area)
            # Reversing the initial lane is a separate replay control.
            shifted = replay(hand, slots, 1 - lane, funded, area)
            assert measure(slots, shifted) == table[x]
        results.append(table)
    assert results[0] == results[1] == EXPECTED
    print("x -> (31 to 18, 11 credits, 18 issues, 17 issues)", results[0])
    print("Ranks 2 and 3. Squared minors", ranks(results[0]))
    return results[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
