"""Find the first unequal copies and replay the added signed books offline."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
D = R["D"]


def archive():
    raw = decompress((HERE / "crossings.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == (
        "7346c48f18dfd50392918481032219aa28ca5007a01865467be6aa86f779aafd"
    )
    return json.loads(raw)


def replay(slots, hand, lane, x, dose, pages, visits=None):
    """Reconstruct all outward and inward postings without the native engine."""
    funded = R["RING"] | {x}
    credit = [dose if u in funded else 0 for u in range(38)]
    h = hand.copy()
    books = [bytearray() for _ in credit]
    spent, remaining = 0, 9 * dose
    while remaining and (visits is None or spent < visits):
        arrivals = {}
        for u in range(lane, 38, 2):
            amount = min(3, credit[u])
            credit[u] -= amount
            for _ in range(amount):
                d = h[u]
                h[u] = (d + 1) % 3
                books[u].append(248 + d)
                v = D[u][d]
                if v == 38:
                    remaining -= 1
                else:
                    arrivals.setdefault(v, []).append(251 + slots[v].index(u))
        for v, received in arrivals.items():
            credit[v] += len(received)
            books[v].extend(sorted(received))
        lane ^= 1
        spent += 1
    if visits is None:
        assert not remaining and not any(credit)
    else:
        assert spent == visits and sum(credit) == remaining > 0
    assert {str(u): w.hex() for u, w in enumerate(books) if w} == pages


def windows(slots, pages):
    """Pair issue and receipt words. Include each marker and exclude the next."""
    all_legs = []
    for u, marker in (
        (11, 248 + D[11].index(18)),
        (18, 251 + slots[18].index(11)),
    ):
        word = bytes.fromhex(pages[str(u)])
        cuts = [i for i, z in enumerate(word) if z == marker]
        all_legs.append([word[i:j] for i, j in zip(cuts, cuts[1:])])
    return list(zip(*all_legs, strict=True))


def counts(block):
    return sum(t >= 251 for a, _ in block for t in a), sum(
        t < 251 for _, b in block for t in b
    )


def least_distinct(pairs):
    for period in range(1, len(pairs) // 2 + 1):
        for start in range(len(pairs) - 2 * period + 1):
            block = pairs[start : start + period]
            if block != pairs[start + period : start + 2 * period]:
                continue
            a, b = counts(block)
            if a and b and a != b:
                return period, start + 1, a, b
    return None


def verify():
    settings = [(35, d) for d in range(1, 90)] + [(31, 88), (31, 89)]
    for (priority, cold, panel), (flip, rows, at36) in zip(
        R["archive"](), archive(), strict=True
    ):
        assert flip is priority
        slots, hand, lane = R["X"]["initial"](1744, priority, cold)
        data = {}
        for x, pages in panel:
            replay(slots, hand, lane, x, 2199, pages, 1466)
            data[x] = windows(slots, pages)
        reference = data[31]
        assert reference == [reference[0]] * len(reference)
        assert counts(reference[:1]) == (3, 3)
        for x, k, a, b in [(15, 116, 348, 324), (35, 39, 117, 111), (28, 47, 141, 135)]:
            w = data[x]
            assert least_distinct(w) == (k, 2, a, b)
            assert w[1:-k] == w[1 + k :]
            for start in (1, 24):
                assert counts(w[start : start + k]) == (a, b)
            assert counts(reference[1 : 1 + a // 3])[0] == a
            assert counts(reference[1 : 1 + b // 3])[1] == b
            print(priority, x, k, a, b)
        for (x, dose, pages), setting in zip(rows, settings, strict=True):
            assert setting == (x, dose)
            replay(slots, hand, lane, x, dose, pages)
            w = windows(slots, pages)
            if dose == 89:
                assert w[1:79] == data[x][1:79]
                assert w[1:40] == w[40:79]
                assert counts(w[1:40]) == (117, 111 if x == 35 else 117)
            elif x == 35:
                assert (
                    len(w) < 79 or w[1:40] != w[40:79] or counts(w[1:40]) != (117, 111)
                )
                if dose == 88:
                    assert w[78][1] != w[39][1]
            else:
                assert x == 31 and dose == 88 and w[1:79] == data[x][1:79]
        replay(slots, hand, lane, 36, 2199, at36, 1466)
        print("Minimum for the two specified copies", 89, "priority", priority)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
