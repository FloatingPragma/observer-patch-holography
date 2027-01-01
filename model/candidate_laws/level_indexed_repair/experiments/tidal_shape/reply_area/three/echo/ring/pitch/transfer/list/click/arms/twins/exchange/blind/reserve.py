"""Read out one of three questions using the same one-unit reserve."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
from itertools import groupby
from pathlib import Path
from runpy import run_path
import json
import sys
from itertools import product

HERE = Path(__file__).resolve().parent
V = run_path(str(HERE / "advance.py"))
R = V["R"]
D, IDS, C = (R[k] for k in ("D", "IDS", "C"))
OUT = HERE / "reserve.json.gz"
SHA = "311d1dd4d4b3068e90b3b1d2219d0020110922adaa67f1a897c31088ac91183b"
EXTRA = HERE / "middle.json.gz"
LATER = "69806e3fff5a3c1585a2c3ec08777ec40f229d406a3a8f9b8ccf4121a7800d10"


def blocks(word, pr, pair):
    _, _, relay, other, _, far = D["outside"](pair)
    slots = D["P"]["slots"](pr)[relay]
    src = 3 + slots.index(pair[1])
    alt = 3 + slots.index(other)
    return [
        (int(src in w), int(alt in w))
        for incoming, group in groupby(word, lambda x: x >= 3)
        if incoming
        for w in [tuple(group)]
    ]


def use(w, pr, pair, m, question):
    bits = blocks(w, pr, pair)
    if len(bits) < 32:
        return False
    n = next(j for j in range(24, 28) if bits[j] == (1, 1)) + 7 + 4 * ((m - 23) // 3)
    if len(bits) < n + 1:
        return False
    if len(bits) >= n + 3:
        return True
    if question == "P":
        return bits[-1] == (0, 0)
    if question == "Z":
        return not bits[n][0]
    if question == "T":
        return not bits[n][1]
    if question == "I":
        return True
    if question == "M":
        return len(bits) == n + 2
    assert question == "L"
    return False


def acquire(extra):
    A = run_path(str(HERE.parent / "acquire.py"))["A"]
    apps = {
        pr: A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), 40, 19) for pr in (False, True)
    }
    for key in D["singles"]():
        pr, pair, _, _ = key
        a, idx = apps[pr]
        for src in pair:
            for rule in ("A", "D"):
                for m in (23, 47, 32) if extra else (23, 47):
                    for q in ("M" if m != 32 else "PZTILM") if extra else "PZTIL":

                        def act(w):
                            return use(w, pr, pair, m, q)

                        args = A, a, idx, key, src, rule, m
                        z = R["run"](*args, False, act)
                        assert z == R["run"](*args, True, act)
                        yield [*key, src, rule, m, q, *z]


def native(extra, record=False):
    path = EXTRA if extra else OUT
    rows = list(acquire(extra))
    data = json.dumps(rows, separators=(",", ":")).encode()
    print(len(rows), sha256(data).hexdigest(), flush=True)
    if record:
        with path.open("xb") as file:
            file.write(compress(data, mtime=0))
    assert decompress(path.read_bytes()) == data


ORDER = (("A", 0), ("A", 1), ("D", 0), ("D", 1))
QUESTIONS = "PZT"
IDEAL = {"P": "0110", "Z": "0101", "T": "1100", "I": "1111", "M": "1211", "L": "0200"}
CODES = ((2, 2, 1), (2, 1, 2), (3, 1, 1))


def answer(book):
    # Receipt gaps on the sponsor's own clock, starting the scan at gap six.
    turns = [
        (i - j) // 3 for j, i in enumerate(k for k, x in enumerate(book) if x >= 3)
    ]
    gaps = [b - a for a, b in zip(turns, turns[1:])]
    j = next(
        i for i in range(5, len(gaps)) if gaps[i] == 2 or gaps[i - 1 : i + 1] == [1, 1]
    )
    start = j if gaps[j] == 2 else j - 2
    code = CODES.index(tuple(gaps[start : start + 3]))
    return code, start, tuple(turns[start : start + 4])


def sources():
    checks = {}
    for pr, p, h, prep, _, sales, _ in D["records"]():
        if prep in (1, 2):
            # Pay through the next issue of each source, starting with it on a fresh copy.
            costs = tuple(job[0][0] for job in sales)
            assert sorted(costs) == [1, 2]
            checks[pr, tuple(p), tuple(h), prep - 1] = costs.index(1)
    return checks


def group():
    checks = sources()
    tables = {}
    for path, digest, size in ((OUT, SHA, 800), (EXTRA, LATER, 640)):
        raw = decompress(path.read_bytes())
        assert sha256(raw).hexdigest() == digest
        seq = json.loads(raw)
        assert len(seq) == size
        for pr, p, h, first, src, rule, m, q, log, r, marks, _ in seq:
            p, h = tuple(p), tuple(h)
            key = pr, p, h, first
            home, near, relay, other, side, far = D["outside"](p)
            words = tuple(map(bytes.fromhex, r))
            assert C["reports"](pr, words) == marks
            initial = checks[pr, p, h, p.index(src)]
            assert p[initial] == src
            w = words[IDS.index(relay)]
            arrived = blocks(w, pr, pair=p)
            j = (
                next(i for i in range(24, 28) if arrived[i] == (1, 1))
                + 7
                + 4 * ((m - 23) // 3)
            )
            assert len(arrived) == 160 and arrived[j] == (1 - initial, int(rule == "D"))
            assert arrived[j + 1] == tuple(1 - x for x in arrived[j])
            # Validate all grants by scanning their recipients' local histories.
            doors = {
                v: next(z for z in words[IDS.index(v)] if z < 3) for v in (near, side)
            }
            t = R["grants"](p, rule, m, doors)
            for v, k, amount in log[:2]:
                threshold, g = t[v]
                page = words[IDS.index(v)]
                cut = next(
                    i
                    for i in range(1, len(page))
                    if page[i - 1] >= 3
                    and page[i] < 3
                    and sum(a >= 3 for a in page[:i]) >= threshold
                )
                assert amount == g and k == cut
            assert len(log) == 3 and set(z[0] for z in log[:2]) == set(t)
            u, k, g = log[-1]
            stops = [i for i in range(1, len(w)) if w[i - 1] >= 3 and w[i] < 3]
            delay = next(r for r in range(3) if use(w[: stops[j + r]], pr, p, m, q))
            assert u == relay and k == stops[j + delay] and g == 1
            book = words[IDS.index(far)]
            foreign = tuple(marks[(40, 19).index(far)])
            assert book.count(2) == 160 and len(foreign) == book.count(3)
            code, at, turns = answer(book)
            assert code == int(IDEAL[q][ORDER.index((rule, initial))])
            assert turns[0] == j - 1
            panels = tables.setdefault((key, m), {}).setdefault(q, {})
            assert (rule, initial) not in panels
            panels[rule, initial] = (delay, words, book, foreign, code)
    assert set(tables) == {(key, m) for key in D["singles"]() for m in (23, 32, 47)}
    return tables


def tally(table):
    # Each input is one of the four first-intake words. Columns are yes signs.
    poles = [tuple(2 * int(x) - 1 for x in IDEAL[q]) for q in QUESTIONS]
    bins = [
        [i for i, x in enumerate(axis) if x == sign]
        for axis in poles
        for sign in (-1, 1)
    ]
    assert len({tuple(b) for b in bins}) == 6
    for k, axis in enumerate(poles):
        counts = tuple(sum(axis[i] > 0 for i in b) for b in bins)
        assert counts == tuple(
            n for j in range(3) for n in ((0, 2) if j == k else (1, 1))
        )
    outcomes = Counter()
    for issue in product("IML", repeat=4):
        code = tuple(table[u][k][-1] for u, k in zip(issue, ORDER, strict=True))
        # Check both eigenvalues of every outcome effect in units of 1/4.
        allowed = True
        for c in set(code):
            take = [i for i, v in enumerate(code) if v == c]
            r2 = sum(sum(axis[i] for i in take) ** 2 for axis in poles)
            allowed &= r2 <= min(len(take), 4 - len(take)) ** 2
        if allowed:
            assert set(code) <= {0, 1}
            outcomes["".join(map(str, code))] += 1
        else:
            outcomes["outside"] += 1
    assert outcomes == Counter(
        {"1111": 8, "0110": 2, "0101": 2, "1100": 2, "outside": 67}
    )
    return outcomes


def verify():
    allcases = group()
    counts = Counter()
    for (key, m), table in allcases.items():
        assert set(table) == set(IDEAL)
        bycode = {}
        for q, quartet in table.items():
            assert set(quartet) == set(ORDER)
            assert len({v[2] for v in quartet.values()}) == len(set(IDEAL[q]))
            assert len({v[3] for v in quartet.values()}) == 4
            for k, (delay, words, book, foreign, code) in quartet.items():
                # Replace the contingent choice by a fixed grant at its actual cut.
                assert (delay, words, book, foreign, code) == table["IML"[delay]][k]
                assert bycode.setdefault(code, book) == book
                counts[m] += 1
        assert len(bycode) == len(set(bycode.values())) == 3
        spectrum = tally(table)
    assert counts == Counter({m: 480 for m in (23, 32, 47)})
    print(counts, spectrum)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if "--native" in sys.argv:
        native(False)
        native(True)
    verify()
