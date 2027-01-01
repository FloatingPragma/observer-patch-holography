"""Joint labels and paid answers in the catcher's final local book."""

from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAID = HERE.parent
PRIOR = "8841d4d9d480faad690904990ccdf59dbadfd94a7b6207ffd2d39cf769018e21"
LATER = "1c72f7e66ba6d10b35f057d113ca9a2c026f85f31c779ca12cb98923c58cdc39"
TARGET = "33363974"


def archive(folder, digest):
    raw = gzip.decompress((folder / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def local(book, buyers, incoming):
    """Read the three courier slots and the direction of each paid exchange."""
    assert len(book) == 69 and all(v // 8 == 7 for v in book[7:16])
    assert sum(v % 8 >= 3 for v in book[:10]) == 7

    def payer(code):
        assert 3 <= code % 8 < 6
        return buyers.index(incoming[code % 8 - 3])

    order = tuple(map(payer, book[7:10]))
    assert sorted(order) == [0, 1, 2]
    answer = []
    for i in range(3):
        first, second = book[10 + 2 * i : 12 + 2 * i]
        answer.append(int(first % 8 < 3))
        issue, paid = (first, second) if answer[-1] else (second, first)
        assert issue % 8 == payer(paid) == i
    return order, tuple(answer)


def indistinguishable(rows, columns):
    counts = Counter(tuple(row[i] for i in columns) for row in rows)
    return sum(n * (n - 1) // 2 for n in counts.values())


def verify():
    before = archive(PAID.parent, PRIOR)
    after = archive(PAID, LATER)
    assert len(before) == len(after) == 2
    assert before[0]["priority"][TARGET] != before[1]["priority"][TARGET]
    bilateral = run_path(str(PAID / "read.py"))["verify"]
    total = Counter()
    for old, new in zip(before, after, strict=True):
        # Replay the independent bilateral match and the buyers' own readings.
        buyers = old["donors"]
        incoming = old["priority"][TARGET]
        assert buyers == new["doors"][TARGET] and incoming == new["priority"][TARGET]
        answers, _, paid, free = bilateral(old, new)
        assert (paid, free) == (12, 393)
        for setting in ("read", "invert", "blind"):
            rows = []
            for name, (first, *_) in old["trials"].items():
                row = new["cases"][name + "/" + setting]
                book = bytes.fromhex(
                    first["words"][TARGET]
                    + row["reports"][TARGET]
                    + row["free"][TARGET]
                )
                order, signs = local(book, buyers, incoming)
                assert "".join(map(str, order)) == name
                assert signs == answers[name, setting]
                rows.append(order + signs)
                total[setting] += 1
            assert {r[:3] for r in rows} == set(permutations(range(3)))
            # Count tied pairs among fifteen, even when retaining only fragments.
            for i in range(3):
                assert indistinguishable(rows, [i]) == 3
                assert indistinguishable(rows, [1, 3 + i]) == (
                    3 if setting == "blind" else 0
                )
            for pair in combinations(range(3), 2):
                assert indistinguishable(rows, pair) == 0
            assert indistinguishable(rows, [3, 4, 5]) == (
                15 if setting == "blind" else 0
            )
    return dict(total)


def control():
    """Supplied two-path effects. Check positivity, resolution and contrast exactly."""
    # v is a pair of amplitudes. Each effect is vv^T/2, for both signs of v[1].
    for a, b in ((1, 0), (F(4, 5), F(3, 5)), (F(3, 5), F(4, 5))):
        assert a * a + b * b == 1
        vs = [(x, s * y) for x, y in ((a, b), (b, a)) for s in (1, -1)]
        assert sum(x * x for x, _ in vs) == sum(y * y for _, y in vs) == 2
        assert sum(x * y for x, y in vs) == 0
        plus = [F((x + y) ** 2, 4) for x, y in vs]
        minus = [F((x - y) ** 2, 4) for x, y in vs]
        assert sum(plus) == sum(minus) == 1
        assert (
            sum(abs(x - y) for x, y in zip(plus, minus, strict=True)) / 2 == 2 * a * b
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Catcher and buyers agree", verify())
    control()
