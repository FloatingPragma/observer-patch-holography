"""Verify the later stops using a one-unit reversal computed from the earlier stops."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forest.py"))
D, IDS = F["D"], F["IDS"]
SHA = "5696c7da9b64233699205b3a4ad8a9d2d73bc91f34b761cc96e477e7c58b18e8"


def supply(h, n8, n23):
    return D["discharge"](h + (n8, 0, 0, n23, 0, 0))[0]


def directions(h):
    return "".join(F["direction"](i, (d - 1) % 3) for i, d in enumerate(h))


def read(words, log, plan, pr, case, t, g):
    cuts, pages = case
    prefix = [w[:k] for w, k in zip(words, cuts, strict=True)]
    assert len(cuts) == 8 and all(0 < k <= len(w) for k, w in zip(cuts, words))
    book = dict(zip(D["P"]["IDS"], prefix, strict=True))
    paid = [(u, j) for u, j in log if j <= len(book[u])]
    assert [u for u, j in paid] == ([8] if g else [])
    for u, v in ((8, 19), (23, 40)):
        slot = 3 + D["P"]["slots"](pr)[u].index(v)
        assert book[u].count(slot) == t
        if u == 8:
            assert book[u][-1] >= 3
            if g:
                j = paid[0][1]
                assert book[u][:j].count(slot) == g and book[u][j - 1] >= 3 > book[u][j]
    first, *challenge = (D["bill"](a, pr) for a in pages)
    balance = Counter(plan)
    balance.update({8: t + int(bool(g)), 23: t})
    hands = []
    for i, u in enumerate(IDS):
        past = [a for a in book[u] if a < 3]
        assert past[0] == D["P"]["FIRST"][i + 1]
        assert all(y == (x + 1) % 3 for x, y in zip(past, past[1:]))
        n = D["counts"](first)[i]
        extra = Counter((past[-1] + j + 1) % 3 for j in range(n))
        balance[u] -= len(past) + n
        for d, v in enumerate(F["DOORS"][i]):
            assert extra[d] == first[3 * i + d]
            balance[v] += past.count(d) + extra[d]
        hands.append((past[-1] + n + 1) % 3)
    assert all(balance[u] == 0 for u in IDS)
    return tuple(hands), challenge


def main():
    old = D["records"]()
    body = decompress((HERE / "after_grant.json.gz").read_bytes())
    assert sha256(body).hexdigest() == SHA
    new = json.loads(body)
    archive = {}
    for m in (59, 83):
        b = decompress((HERE / f"shift{m}.json.gz").read_bytes())
        assert sha256(b).hexdigest() == F["G"]["DIGEST"][m]
        archive[m] = iter(json.loads(b))
    repeats = {}
    expected = F["forecast"]()
    for (m, pr, p, cases), (n, flag, g, later) in zip(old, new, strict=True):
        priority, plan, log, r, _ = next(archive[m])
        assert (m, pr, p) == (n, flag, g) == (m, priority, plan)
        assert len(cases) == len(later) == 4
        words = tuple(map(bytes.fromhex, r))
        panel = repeats.setdefault((m, pr), {})
        for t, (a, b) in enumerate(zip(cases, later, strict=True), 24):
            initial, (bill,) = read(words, log, plan, pr, a, t, 0)
            assert supply(initial, 4, 4) == initial
            predicted = supply(initial, m % 4 + 1, m % 4)
            assert supply(predicted, 0, 1) == initial
            assert supply(initial, m % 4, m % 4) != predicted
            final, (one, bill2) = read(words, log, plan, pr, b[:2], t + m, m)
            assert predicted == final
            u, v = directions(initial), directions(final)
            assert one == D["probe"](final, (3,))
            restored = tuple(
                (d + n) % 3 for d, n in zip(final, D["counts"](one), strict=True)
            )
            assert restored == initial
            assert expected[u] == bill == bill2
            assert D["bill"](b[2], pr) == expected[v]
            assert u not in panel
            panel[u] = v
    reference = repeats[59, False]
    assert len(repeats) == 4 and all(row == reference for row in repeats.values())
    assert set(reference) == set(reference.values()) == set(expected)
    assert all(next(v, None) is None for v in archive.values())
    counts = Counter((a[3], b[3]) for a, b in reference.items())
    matrix = [[counts[x, y] for y in "LRO"] for x in "LRO"]
    assert matrix == [[0, 54, 34], [0, 0, 88], [88, 34, 22]]
    different = sum(expected[u] != expected[v] for u, v in reference.items())
    assert different == 316
    print("No reversal, different paired probe", different)
    a, b = -(88**2), 320 * 54 // 2 - 88**2
    assert a - b < 0 and a + b < 0
    print(len(old) * 4, "paired stops", matrix, "eigenvalues", a - b, a + b)
    return matrix


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
