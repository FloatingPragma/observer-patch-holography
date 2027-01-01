"""Read matched causal prefixes, without reconstructing simultaneous registers."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

DIGEST = "9e80011b8144c9c0fff7b32c45056e108b9a30428e78ddbe9f1a5027220c9cbd"
N = 1 << 19
FIRST = 513
PARENTS = (0, 1, 2, 3, 1, 5, 6, 6, 8, 9, 0, 11, 12, 13, 14, 12, 16, 16, 18, 18, 0)
H = (
    10448955,
    4688145,
    1785960,
    669735,
    223245,
    1829520,
    800415,
    266805,
    304920,
    114345,
    38115,
    4114336,
    1894053,
    721544,
    270579,
    90193,
    846279,
    282093,
    362691,
    120897,
    120897,
    0,
    0,
)


def words(row, deposit=1_340_000):
    ids = row["ids"]
    assert ids[0] == 0 and ids[21] == 7 and len(set(ids)) == 22
    sites = ids + [row["sink"]]
    near = [[sites.index(u) for u in d] for d in row["near"]]
    order = [[ids.index(u) for u in d if u != -1] for d in row["order"]]
    books = list(map(bytes.fromhex, row["words"]))
    transfers = Counter()
    for i, w in enumerate(books):
        peers = [x + y - i for x, y in enumerate(PARENTS, 1) if i in (x, y)]
        assert sorted(order[i]) == sorted(peers)
        assert sorted(near[i]) == sorted(peers + [22] * (3 - len(peers)))
        assert row["addresses"][i][1] == ids[i] % 2
        if i != 21:
            assert 3 * H[i] - sum(H[j] for j in near[i]) == 43 * N * (i == 0)
        count = 0
        for b in w:
            if b < 3:
                assert b == (row["first"][i] + count) % 3
                count += 1
            else:
                assert b - 3 < len(order[i])
        assert 2 * count - len(w) == deposit * (i == 21)
        for k, j in enumerate(near[i]):
            transfers[i, j] += w.count(k)
        for k, j in enumerate(order[i]):
            transfers[j, i] -= w.count(3 + k)
    assert sum(transfers.values()) == deposit
    assert not any(v for (i, j), v in transfers.items() if j != 22)
    return books, near, order


def marks(row, extra=3, deposit=1_340_000):
    books, near, order = words(row, deposit)
    # Neither the feeder nor its causal past enters the passive observer set.
    charges = [(H[i] - H[a], H[c] - H[i], 0) for i, (a, _, c) in enumerate(near)]
    read = [0] * 21
    stock = [0] * 21
    last = [None] * 21
    pending = [[0] * 21 for _ in range(21)]
    seen = set()
    total = 0
    held = 0
    crossing = 0

    def advance(i):
        nonlocal total, held, crossing
        event = books[i][read[i]]
        read[i] += 1
        if event < 3:
            stock[i] -= 1
            assert stock[i] >= 0
            held -= H[i]
            if last[i] is not None:
                total -= charges[i][last[i]]
            seen.add(i)
            total += charges[i][event]
            last[i] = event
            dest = near[i][event]
            if dest < 21:
                pending[i][dest] += 1
                crossing += H[dest]
            return False
        payer = order[i][event - 3]
        if payer != 21:
            while not pending[payer][i]:
                advance(payer)
            pending[payer][i] -= 1
            crossing -= H[i]
        else:
            assert i == 0
        stock[i] += 1
        held += H[i]
        return payer == 21

    complete = None
    bad = 0
    prev = None
    stream = []
    for n in range(1, FIRST + N + extra):
        while not advance(0):
            pass
        if len(seen) == 21 and complete is None:
            complete = n
        if n >= FIRST:
            assert complete is not None
            value = (total + held + crossing) % N
            if prev is not None:
                assert (value - stream[-1]) % N == H[0] % N
                bad += (total - prev) % N != H[0] % N
            prev = total
            stream.append(value)
    assert sum(charges[i][d] for i, d in enumerate(last)) == total
    assert sum(H[i] * stock[i] for i in range(21)) == held
    assert sum(n * H[j] for r in pending for j, n in enumerate(r)) == crossing
    assert bad > 0
    print(
        row["level"],
        row["reverse_priority"],
        "all seen",
        complete,
        "phase",
        stream[0],
        "uncorrected misses",
        bad,
    )
    return stream


def sample(stream):
    assert len(stream) == N + 3
    outputs = [(p >> (10 if p & 1 else 1)) & 511 for p in stream]
    pairs = Counter(zip(outputs[:N], outputs[1:]))
    assert len(pairs) == 512**2 and set(pairs.values()) == {2}
    low = [(p >> 1) & 511 for p in stream]
    assert len(set(zip(low[:N], low[1:]))) == 1024
    gaps = Counter((b - a) % 8 for a, b in zip(outputs[:N], outputs[2:]))
    assert gaps == {0: 231936, 1: 30208, 3: 262144}
    return outputs


def outlets():
    """Check every B response against the complete four-group payment books."""
    here = Path(__file__).resolve().parent
    decoder = run_path(str(here / "detector.py"))
    decoder["check"]()
    replay = run_path(str(here.parent / "read.py"))["T"]["replay"]
    data = decompress((here / "outlet.json.gz").read_bytes())
    assert (
        sha256(data).hexdigest()
        == "5e8e04133b7a942ada25af37519ed174e962667e116dda04029e159707816083"
    )
    lab = json.loads(data)
    chart = {int(k): v for k, v in lab["chart"].items()}
    assert lab["reader"] == lab["cells"][1]["y"] == 32670820
    assert len(lab["rows"]) == 1024
    results = [[], []]
    for i, record in enumerate(lab["rows"]):
        axis, word = divmod(i, 512)
        cfg = decoder["decode"](word, axis)
        expected = {}
        for j, (c, d) in enumerate(zip(lab["cells"], cfg, strict=True)):
            _, books = replay(chart, c, d, 0, int(j == 1))
            expected.update(books)
        assert expected == record
        (mark,) = bytes.fromhex(record[str(lab["reader"])])
        assert mark % 8 >= 3 and mark // 8 in (5, 7)
        results[axis].append(int(mark // 8 == 7))
    return results


def compare(results, outputs):
    for codes, expected in zip(results, (262144, 327376), strict=True):
        bits = bytes(codes[w] for w in outputs)
        assert sum(bits[:N]) == N // 2
        assert sum(a == b for a, b in zip(bits[:N], bits[1:])) == N // 2
        assert sum(a == b for a, b in zip(bits[:N], bits[2:])) == expected


def main():
    raw = decompress(Path(__file__).with_name("books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    rows = json.loads(raw)
    assert [(r["level"], r["reverse_priority"]) for r in rows] == [
        (level, p) for level in (2, 202) for p in (False, True)
    ]
    results = outlets()
    for row in rows:
        compare(results, sample(marks(row)))
    print(
        "B straight V on balanced Z and L. Agreements two marks apart 262144 and 327376."
    )
    print(
        "Every ordered adjacent pair twice. D's U writer agrees after two marks 231936 times."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
