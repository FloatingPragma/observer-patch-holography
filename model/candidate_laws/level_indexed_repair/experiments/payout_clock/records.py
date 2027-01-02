"""Read the long purchases using only launches and matched receipts for the forecasts."""
from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

HERE = Path(__file__).resolve().parent
SHELLS = HERE.parents[1] / "openRSI/thermal/shells"
A = run_path(str(SHELLS / "extra_ten.py"))
DIGEST = "f1527fbda981ab54d6c41ab4bbc50db6e15c0463e1ecb4f7448705f7ec459743"
R = 257
COUNT = 6 * R


class Local(NamedTuple):
    sizes: str
    steps: tuple
    returns: tuple


def launches(book):
    """Stop when the last receipt has been spent. There is no grant to 23."""
    n = start = last = 0
    sizes, steps, returns = [], [], []
    for end, peer in enumerate(book, 1):
        if peer > 0:
            n += 1
            if peer == 40:
                returns.append(len(sizes))
            continue
        n -= 1
        assert n >= 0
        if n:
            continue
        portion = book[start:end]
        size = len(portion) // 2
        assert 1 <= size <= 3 and len(portion) == 2 * size
        assert all(p > 0 for p in portion[:size])
        assert all(p <= 0 for p in portion[size:])
        if -40 in portion:
            assert portion.count(-40) == 1
            sizes.append(str(size))
            steps.append(tuple(book[last:end]))
            last = end
        start = end
    assert start == len(book)
    return Local("".join(sizes), tuple(steps), tuple(returns))


def replay(rev, opening, grants, words, raw):
    """Check all eight books with the payment recurrence, including the tail."""
    left, right, *rest = grants
    replica = A["W"]["Replay"](opening, rev, 21, left, 38, right)
    peers = (10, 3, 8, 19, 23, 40)
    for u, count in zip(peers[:len(rest)], rest, strict=True):
        replica.stock[u] += count
    # Each nonempty transfer consumes a recorded issue. At most
    # one empty half-visit can separate successive nonempty ones.
    for _ in range(1 + sum(map(len, words))):
        if not any(replica.stock.values()):
            break
        replica.step()
    assert not any(replica.stock.values())
    assert replica.report() == (words, raw)


def measured(words, rev):
    books = A["P"]["decode"](words, rev)
    record = launches(books[23])
    assert set(books[40]) <= {23, -23, 0}
    assert books[40].count(23) == len(record.sizes)
    assert books[40].count(-23) == len(record.returns)
    return record, tuple(books[40])


def read():
    raw = decompress((HERE / "purchases.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    return json.loads(raw)


def forecast(record, book, marks, short, x):
    block = short.steps[2:8]
    assert len(block) == 6 and sum(map(len, block)) == 36
    target = "112131" * R if x else "112111" + "222111" * (R - 1)
    assert record.sizes[:COUNT] == target
    assert record.steps[2:COUNT - 4] == block * (R - 1)
    assert record.returns[:COUNT // 3] == tuple(range(1, COUNT, 3))
    assert book[:2 * COUNT] == (23, -23, 23, 0, 23, 0) * (COUNT // 3)
    assert marks[:COUNT] == [120 + 3 * (j // 3) for j in range(COUNT)]


def check():
    batches = run_path(str(HERE / "acquire.py"))["BATCHES"]
    families = []
    for group, base in zip(read(), A["read"](), strict=True):
        key, opening, *cases = group
        assert group[:2] == base[:2]
        rev = key[0]
        assert key == [bool(len(families)), 0, 0, 1, 113, 118]
        assert [tuple(g) for g, _, _ in cases] == batches
        short = [measured(b[1], rev)[0] for b in base[2:4]]
        prefixes = {}
        triple, local = [], []
        for grants, words, raw in cases:
            replay(rev, opening, grants, words, raw)
            record, book = measured(words, rev)
            left, right, x = grants
            index = list(A["D"]).index(40)
            if (left, right) == (5150, 5153):
                triple.append((words[index], raw[1]))
                assert record.returns[:COUNT // 3] == tuple(range(1, COUNT, 3))
                local.append(record)
            if x == 2:
                assert all(q.sizes[:1] == record.sizes[:1] and q.sizes[1] != record.sizes[1]
                           for q in short)
                assert record.sizes == "12" * 773
                continue
            forecast(record, book, raw[1], short[x], x)
            prefix = words[index][:4 * COUNT], raw[1][:COUNT]
            assert prefixes.setdefault((left, right), prefix) == prefix
        assert len(triple) == 3 and triple[0] == triple[1] == triple[2]
        assert len(triple[0][1]) == 1546
        for record in local:
            # Extra check for the date proofs, including four launches
            # beyond the predeclared repeat and the two-unit control.
            assert record.steps[2:COUNT] == (record.steps[2:8] * R)[:COUNT - 2]
        families.append(tuple(local))
        a, b = [v.steps[2:8] for v in short]
        for j in (0, 3):
            assert Counter(sum(a[j:j + 3], ())) == Counter(sum(b[3 - j:6 - j], ()))
            assert len(sum(a[j:j + 3], ())) == 18
    assert len(families) == 2
    return families


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    print("16 forecasts and two controls. All 18 replayed to clearance.")
