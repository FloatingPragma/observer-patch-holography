"""Follow the reserved reports from U back to B on the original preparation."""
from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PR = run_path(str(HERE / "priority.py"))
LAB = PR["LAB"]
A, B, C, U, V, Y, Z = (PR[k] for k in "ABCUVYZ")


def acquire(level, descending, reverse, stop=80):
    sys.path.insert(0, str(LAB["HERE"].parents[6]))
    sys.path.insert(0, str(LAB["HERE"].parents[3]))
    from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import registration

    mirror = run_path(str(LAB["LAB"]["LAB"]["legacy"] / "mirror_run.py"))
    design = (level, 1, descending, 4, 28)
    pairs, words = LAB["capture"](mirror, registration, design, reverse, (A, C, U), stop=stop)
    _, sites, keep, _, offsets = LAB["panel"](level, 1, reverse)
    decode = PR["CIRCUIT"]["BOOK"]["READ"]["READ"]["decode"]
    books = {}
    for x, raw in zip(keep, words, strict=True):
        h = sites[x]
        ops = bytes(op & 7 for op in bytes.fromhex(raw))
        books[x] = tuple(decode(h, offsets[h], descending, ops.hex()))
    assert len(books) == 85
    return books, [m[1] for m in pairs], words


def prediction(n):
    return ((U, n, B, n+2), (B, n+3, U, n+1), (U, n+2, V, n+1),
            (V, n+2, A, n+3), (A, n+3, Y, n+3), (Y, n+4, Z, n+3), (Z, n+3, B, n+5))


def score(books, marks, n):
    transfers = PR["BASE"]["PATTERN"]["contacts"](books)
    links = tuple((i, j) in transfers[x, y] for x, i, y, j in prediction(n))
    at_b = marks[2][1]
    assert at_b == sorted(at_b)
    first = next((i for i, value in enumerate(at_b, 1) if value >= n+2), None)
    return ''.join(str(int(b)) for b in links), first, at_b[n+3:n+5]


SWITCH = run_path(str(HERE / "switch.py"))
TRIALS = ((202, True), (202, False), (5, True))
FILE = HERE / "returns.json.gz"
DIGEST = "0b66d6df9cb654af8325e98ead25845030eb755c105c80de23f041a62123cf46"


def encode(books, marks):
    return [[x, "".join(map(str, book))] for x, book in sorted(books.items())], marks


def decode(row):
    entries, marks = row
    books = {tuple(x): tuple(map(int, book)) for x, book in entries}
    assert len(books) == len(entries) == 85
    return books, marks


def record():
    for level, desc in TRIALS:
        books, pairs, words = acquire(level, desc, False)
        assert acquire(level, desc, True) == (books, pairs, words)
        yield [level, desc], encode(books, pairs)
    for mask, c, z in SWITCH["CASES"]:
        data = SWITCH["panel"](mask, False)
        assert data == SWITCH["panel"](mask, True)
        for (u, b), (books, marks) in sorted(data.items()):
            yield [mask, u, b], encode(books, marks)


def check():
    raw = gzip.decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    results = {tuple(key): decode(row) for key, row in json.loads(raw)}
    assert len(results) == 19
    earlier = {q: books for (level, _, _, _, q), books, _ in PR["CIRCUIT"]["records"](True)
               if level == 202 and q in PR["BASE"]["MASKS"]}
    for label in TRIALS:
        books, pairs = results[label]
        for n in (12, 24, 36, 48):
            value = score(books, pairs, n)
            if label == (202, True):
                assert value == ("1111111", n+5, [n, n+2])
                assert pairs[2][0][n-1:n+2] == [n, n+3, n+3]
            elif label == (202, False):
                assert value == ("1000010", n+5, [n, n+4])
                assert (n+3, n+2) in PR["BASE"]["PATTERN"]["contacts"](books)[B, U]
            elif n >= 36:
                assert value == ("0000101", n+4, [n+3, n+3])
            print(label, n, value)
    total = [0, 0, 0]
    for mask, c, z in SWITCH["CASES"]:
        data = {(u, b): results[mask, u, b] for u in (0, 1) for b in (0, 1)}
        for x, book in earlier[mask].items():
            assert data[0, 0][0][x][:len(book)] == book
        counts = SWITCH["score"](data, mask, c, z)
        if mask == 28:
            books, pairs = results[202, True]
            assert data[0, 0] == (books, pairs[2])
        else:
            total = [a+b for a, b in zip(total, counts, strict=True)]
    print("Held final marks, one receipt earlier, directed matches:", total)
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if len(sys.argv) > 1:
        if sys.argv[1:] != ["--replay"]:
            raise SystemExit("Use --replay to repeat the settlements.")
        assert json.dumps(list(record()), separators=(",", ":")).encode() == gzip.decompress(FILE.read_bytes())
    check()
