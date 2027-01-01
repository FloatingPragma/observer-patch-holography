"""Read the next 32 mutual payments of Y and Z and project the signed order."""
from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RELAY = run_path(str(HERE / "relay.py"))
LAB = RELAY["LAB"]
Y, Z = RELAY["Y"], RELAY["Z"]
LEDGER = run_path(str(HERE.parents[1] / "midpoint/check.py"))["ledger"]
OFFSET = {19: 0, 22: 1, 25: -1, 28: 0}
FILE = HERE / 'intake.json.gz'


def acquire():
    sys.path.insert(0, str(LAB["HERE"].parents[6]))
    sys.path.insert(0, str(LAB["HERE"].parents[3]))
    from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import registration

    mirror = run_path(str(LAB["LAB"]["LAB"]["legacy"] / "mirror_run.py"))
    decode = RELAY["PR"]["CIRCUIT"]["BOOK"]["READ"]["READ"]["decode"]
    for q in OFFSET:
        runs = []
        for reverse in (False, True):
            _, sites, keep, _, offsets = LAB["panel"](202, 1, reverse)
            pairs, words = LAB["capture"](mirror, registration, (202, 1, True, 4, q),
                                          reverse, (Z,), target=Y, stop=96)
            runs.append((pairs[0][1], words))
        assert runs[0] == runs[1]
        books = {}
        for x, raw in zip(keep, words, strict=True):
            h = sites[x]
            ops = bytes(op & 7 for op in bytes.fromhex(raw))
            books[x] = tuple(decode(h, offsets[h], True, ops.hex()))
        yield q, RELAY["encode"](books, pairs[0][1])


def measure(before, books, marks):
    last, sent = LEDGER(before)
    now, matched = LEDGER(books)
    for x in before:
        assert books[x][:len(before[x])] == before[x]
    assert all(len(marks[i]) == sum(t >= 3 for t in books[x]) for i, x in enumerate((Z, Y)))
    predicted = reports = shifted = repeated = count = 0
    for (x, i), (y, j) in sent.items():
        if {x, y} != {Y, Z} or i <= 96:
            continue
        count += 1
        credit, target = last[x, i][0] + 12, last[y, j][0] + 12
        reading = marks[0 if y == Z else 1]
        ok = matched.get((x, i+24)) == (y, j+24)
        predicted += ok
        if ok:
            assert now[x, i+24][0] == credit and now[y, j+24][0] == target
            repeated += groups(books[x])[i+24]-groups(books[x])[i] == (
                groups(books[y])[j+24]-groups(books[y])[j])
        reports += reading[target-1:target] == [credit]
        shifted += reading[target-2:target-1] == [credit]
    assert sum({x, y} == {Y, Z} and i > 120
               for (x, i), (y, _) in matched.items()) == count
    return count, predicted, reports, shifted, repeated


def groups(word):
    starts = [0]
    for i, op in enumerate(word):
        starts.append(starts[-1] + int(i > 0 and word[i-1] < 3 <= op))
    return starts


def projection(books, marks):
    """The strongest strict precedences at Y and Z via all 85 retained books."""
    _, sent = LEDGER(books)
    sender = {arrival: issue for issue, arrival in sent.items()}
    assert len(sender) == len(sent)
    ticks = {x: [i for i, op in enumerate(books[x], 1) if op >= 3] for x in (Y, Z)}
    starts = {x: groups(books[x]) for x in (Y, Z)}

    @cache
    def latest(u, i, src):
        if not i or u == src:
            return i
        prior = latest(u, i-1, src)
        if (u, i) in sender:
            prior = max(prior, latest(*sender[u, i], src))
        return prior

    limits = []
    for src, dst, readings in ((Y, Z, marks[0]), (Z, Y, marks[1])):
        if readings:
            assert len(readings) == len(ticks[dst])
            for operation, mark in zip(ticks[dst], readings, strict=True):
                last = latest(dst, operation, src)
                assert sum(t <= last for t in ticks[src]) == mark
        previous = 0
        bounds = set()
        for j in range(1, len(books[dst])+1):
            i = latest(dst, j, src)
            if i > previous:
                s, t = (i, j) if src == Y else (j, i)
                bounds.add((s-t, starts[Y][s]-starts[Z][t]))
                previous = i
        limits.append(bounds)
    return limits


def local_price_check(books):
    _, sent = LEDGER(books)
    for x, i, y, j in ((Z, 1, Y, 1), (Y, 7, Z, 7), (Y, 14, Z, 13), (Z, 19, Y, 20)):
        assert sent[x, i] == (y, j)
    for x, i in ((Y, 1), (Y, 14), (Z, 1), (Z, 13)):
        assert sorted(books[x][i:i+6]) == list(range(6))
    # The same obstruction under charging by the departing operation,
    # on a separate pair of observers in the same panel.
    x, y = (1, 3), (0, 3)
    for s, i, t, j in ((x, 6, y, 6), (y, 12, x, 12), (y, 18, x, 18), (x, 24, y, 24)):
        assert sent[s, i] == (t, j)
    for h in (x, y):
        for i in (6, 18):
            assert sorted(books[h][i-1:i+5]) == list(range(6))

    u, v = RELAY["U"], RELAY["V"]
    price = Counter()
    for x, i, y, j, weight in ((u, 4, v, 1, 6), (u, 28, v, 25, 1), (v, 6, u, 6, 7)):
        assert sent[x, i] == (y, j)
        for h, k, w in ((x, i, weight), (y, j, -weight)):
            issues = sum(op < 3 for op in books[h][:k])
            vector = (1, issues, k-issues, groups(books[h])[k])
            for r, amount in enumerate(vector):
                price[h, r] += amount*w
    assert [price[h, r] for h in (u, v) for r in range(4)] == [0, 5, 5, 0, 0, 9, 2, 0]


def delays(books, offset):
    """The affine delay expressions on each directed contact."""
    _, sent = LEDGER(books)
    starts = {x: groups(books[x]) for x in (Y, Z)}
    for x in (Y, Z):
        assert all(starts[x][i]-starts[x][i-24] == 8 for i in range(121, 145))
    for x, y, expected in ((Y, Z, {(0, -1), (1, -1), (3, -1)}),
                           (Z, Y, {(0, 0), (-1, 0)})):
        d = offset if x == Y else -offset
        values = [(i-j-d, starts[x][i]-starts[y][j])
                  for (u, i), (v, j) in sent.items() if (u, v) == (x, y)]
        assert len(values) == 24 and set(values) == set(values[-4:]) == expected
        assert values[-8:-4] == values[-4:]


def usable(books):
    """Separate origin for each comparison, direct payments only, g=4."""
    groups_at = {x: groups(word) for x, word in books.items()}
    _, sent = LEDGER(books)
    boundary = {}
    for (x, i), (y, j) in sent.items():
        lower = i-j + 4*(groups_at[x][i]-groups_at[y][j])
        boundary[x, y] = max(boundary.get((x, y), lower), lower)
    assert all((y, x) in boundary for x, y in boundary)
    return sum(v + boundary[y, x] < 0 for (x, y), v in boundary.items() if x < y), len(boundary)//2


def check():
    base = gzip.decompress(RELAY['FILE'].read_bytes())
    assert sha256(base).hexdigest() == RELAY["DIGEST"]
    old = {tuple(k): RELAY["decode"](row)[0] for k, row in json.loads(base)}
    raw = gzip.decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == "6c8999447763dc1e135af6a70a85050dede608df1de891cf4b57110c2bc26f7e"
    total = [0]*5
    for q, row in json.loads(raw):
        before = old[q, 0, 0]
        books, marks = RELAY["decode"](row)
        assert all((len(before[x]), len(books[x])) == (120, 144) for x in (Y, Z))
        result = measure(before, books, marks)
        assert result == (8, 8, 8, 0, 8)
        total = [a+b for a, b in zip(total, result, strict=True)]
        a = OFFSET[q]
        delays(books, a)
        expected = [{(a, -1), (a+1, -1), (a+3, -1)}, {(a, 0), (a+1, 0), (a+3, 2)}]
        assert projection(before, ([], [])) == projection(books, marks) == expected
        assert usable(books) == (88, 111)
        if q == 28:
            local_price_check(books)
    assert total == [32, 32, 32, 0, 32]
    assert projection(old[202, False], ([], [])) == [{(0, -1), (1, -1)}, {(-1, 0), (0, 0)}]
    lower, upper = projection(old[5, True], ([], []))
    assert (2, -1) in lower and (-1, -1) in upper
    assert usable(old[5, True]) == (4, 111)
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if len(sys.argv) > 1:
        if sys.argv[1:] != ["--replay"]:
            raise SystemExit("Use --replay to repeat the settlements.")
        assert json.dumps(list(acquire()), separators=(",", ":")).encode() == gzip.decompress(FILE.read_bytes())
    print(check())
