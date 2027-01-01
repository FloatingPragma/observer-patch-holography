"""Recover a repeated buyer order from five preparations, using local books."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "advance.py"))
E, F, M, R, HOMES, OPEN, START, Q = (
    A[k] for k in ("E", "F", "M", "R", "HOMES", "OPEN", "START", "Q")
)
MOVE = A["rotate"]
# A balanced witness. Digits are positions in HOMES = (0, 7, 33, 65).
CONTROL = (
    "331333033203123133233233213322003233313233002232132213021233232003232022"
    "111101112113000110232100211020101021120123231011200003123223021201010130"
    "023101201203213022301210023120101110230001323012320031012103102301321230"
)
WORD = tuple(HOMES[int(k)] for k in CONTROL)
STARTS = [MOVE(START, (0,)*j) for j in range(5)]
DIGEST = "46bf3f6de65d075a69235bee29640fe9015257e78032261e99ec7fb28486b6b0"


def local(s, buyer):
    data = {u: bytearray() for u in HOMES}
    src = None
    for u, d in R[s, buyer][0]:
        if src is not None:
            data[u].append(3+F["PANEL"]["incoming"][str(u)].index(src))
        data[u].append(d)
        src = u
    return {u: bytes(w) for u, w in data.items() if w}


LABEL = {(s, b): local(s, b) for s, b in product(OPEN, HOMES)}


def disjoint(s, a, b):
    x, y = LABEL[s, a], LABEL[s, b]
    common = x.keys() & y.keys()
    if common:
        assert any(x[u][0] != y[u][0] for u in common)
        return False
    assert LABEL[M[s][a], b] == y and LABEL[M[s][b], a] == x
    assert M[M[s][a]][b] == M[M[s][b]][a]
    return True


def translate():
    # Each start t has a common prefix translating all later openings.
    prefix = {START: ()}
    queue = [START]
    for s in queue:
        for b in HOMES:
            t = M[s][b]
            if t not in prefix:
                prefix[t] = prefix[s] + (b,)
                queue.append(t)
    assert set(prefix) == set(OPEN)
    assert max(map(len, prefix.values())) == 5
    table = {(t, s): MOVE(s, prefix[t]) for t, s in product(OPEN, OPEN)}
    for t in OPEN:
        assert {table[t, s] for s in OPEN} == set(OPEN)
        for s, b in product(OPEN, HOMES):
            assert table[t, M[s][b]] == M[table[t, s]][b]
    return table


def invisible():
    # An index denotes an adjacent pair that can change places without
    # changing any local record from the indicated starting opening.
    masks = {}
    for t in OPEN:
        s = t
        mask = 0
        for i, (a, b) in enumerate(zip(WORD, WORD[1:])):
            if a != b and disjoint(s, a, b):
                mask |= 1 << i
            s = M[s][a]
        masks[t] = mask
    return masks


def partner():
    mask = (1 << len(WORD))-1
    invisible_at = invisible()
    for s in STARTS[:4]:
        mask &= invisible_at[s]
    i = (mask & -mask).bit_length()-1
    assert i >= 0
    return WORD[:i]+WORD[i:i+2][::-1]+WORD[i+2:], i


def common(masks, x):
    for m in masks:
        x &= m
    return x


def proof():
    shift = translate()
    cases = [(s, a, b) for s in OPEN for a, b in combinations(HOMES, 2)]
    masks = {t: sum(1 << j for j, (s, a, b) in enumerate(cases)
                    if disjoint(shift[t, s], a, b)) for t in OPEN}
    other = [t for t in OPEN if t != START]
    assert len(cases) == 324
    assert common((masks[t] for t in STARTS), masks[START]) == 0
    for n, best in enumerate((150, 60, 9, 3, 0)):
        counts = Counter(common(choice, masks[START]).bit_count()
                         for choice in combinations([masks[t] for t in other], n))
        print(n+1, "starts. Minimum missed", min(counts), "covers", counts[0])
        assert min(counts) == best
    assert counts[0] == 130

    # A single word defeats any deterministic choice of three further
    # starts based on the preceding records, including repeated starts.
    events = A["records"](WORD)
    assert len({(s, b) for s, b, _ in events}) == len(WORD) == 216
    assert A["histogram"](WORD) == Q
    hidden = invisible()
    worst = min(common(choice, hidden[START]).bit_count()
                for choice in combinations([hidden[t] for t in other], 3))
    assert worst >= 1
    alt, i = partner()
    assert A["histogram"](alt) == Q
    print("At least", worst, "hidden adjacent pair(s). Swap at positions", i+1, i+2)


def decode(books):
    openings = STARTS.copy()
    seq = []
    tapes = [dict(zip(HOMES, bank, strict=True)) for bank in books]
    while any(w for tape in tapes for w in tape.values()):
        allowed = []
        for b in HOMES:
            if all(tape[u].startswith(word)
                   for tape, s in zip(tapes, openings, strict=True)
                   for u, word in LABEL[s, b].items()):
                allowed.append(b)
        b, = allowed
        seq.append(b)
        for tape, s in zip(tapes, openings, strict=True):
            for u, word in LABEL[s, b].items():
                tape[u] = tape[u][len(word):]
        openings = [M[s][b] for s in openings]
    return tuple(seq)


def acquire():
    bank = run_path(str(E["EX"] / "acquire.py"))["BANK"]
    warm = list(bank["F"]["WARM"])
    data = [bank["acquire"](warm + [0]*n + list(w))
            for w in (WORD, partner()[0]) for n in range(5)]
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


def verify():
    proof()
    target = HERE / "five.json.gz"
    if sys.argv[1:]:
        raw = acquire()
        print(sha256(raw).hexdigest(), flush=True)
        if sys.argv[1:] == ["--record"] and not target.exists():
            with target.open("xb") as out:
                out.write(compress(raw, mtime=0))
        assert raw == decompress(target.read_bytes())
    raw = decompress(target.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    banks = json.loads(raw)
    assert len(banks) == 10
    r = A["A"]["P"]["PASS"]["LOC"]["R"]
    trials = []
    for i, expected in enumerate((WORD, partner()[0])):
        books = []
        for n in range(5):
            bank = banks[5*i+n]
            prefix = r["book"](r["WARM"] + (0,)*n)
            words = []
            for full, start in zip(bank["books"], prefix["books"], strict=True):
                assert full.startswith(start)
                words.append(bytes.fromhex(full[len(start):]))
            books.append(tuple(words))
        result = decode(books)
        assert result == expected
        trials.append(books)
        for n in range(5):
            lab = r["book"](r["WARM"]+(0,)*n+tuple(HOMES.index(u) for u in result))
            assert all(lab[key] == banks[5*i+n][key]
                       for key in ("books", "funding", "collector", "cuts"))
    assert trials[0][:4] == trials[1][:4] and trials[0][4] != trials[1][4]
    for u, x, y in zip(HOMES, trials[0][4], trials[1][4], strict=True):
        diff = next((i for i, (a, b) in enumerate(zip(x, y)) if a != b), None)
        if diff is not None:
            ticks = sum(c >= 3 for c in x[:diff])
            print("Reader", u, "entry", diff+1, "after", ticks, "receipts", x[diff], y[diff])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--acquire"]):
        raise SystemExit("Enable assertions. --record writes only a missing archive.")
    verify()
