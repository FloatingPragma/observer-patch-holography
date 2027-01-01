"""Recover a cleared grant order from the local books of observer 0 alone."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FIVE = run_path(str(HERE / "five.py"))
A, E, F, M, HOMES, OPEN, START, MOVE, Q, LABEL = (
    FIVE[k] for k in ("A", "E", "F", "M", "HOMES", "OPEN", "START", "MOVE", "Q", "LABEL")
)
PREFIXES = (
    (), (0, 0), (0, 0, 0, 0),
    (0, 7, 7, 33), (0, 7, 7, 65), (0, 7, 33, 33),
    (0, 7, 65, 65), (0, 33, 33, 65), (0, 33, 65, 65),
)
STARTS = tuple(MOVE(START, w) for w in PREFIXES)
# Digits index HOMES. This Euler tour contains all 102 required adjacent pairs.
CONTROL = (
    "332132121321132132032132103213232132110221321313213021321302033213212321"
    "322213213000000132131213213132103213203321321213212000003132130000002000"
    "000213211132132000000321320132130000010300000021321213213000132131321320"
)
WORD = tuple(HOMES[int(i)] for i in CONTROL)
PARTNER = WORD[:19] + WORD[19:21][::-1] + WORD[21:]
DIGEST = "2049cb206ac7fd29f3422de5a116adbe64d4ba7161ed703eaeac35d5fcc6024b"


def emit(s, b):
    return LABEL[s, b].get(0, b"")


def conflict(s, a, b):
    x, y = emit(s, a), emit(s, b)
    return bool(x and y and x[0] != y[0])


def project(start, word):
    tape = bytearray()
    s = start
    for b in word:
        tape.extend(emit(s, b))
        s = M[s][b]
    assert s == start
    return bytes(tape)


def decode(books):
    # The reader gets precisely nine local suffixes in known preparation order.
    tapes = list(books)
    states = list(STARTS)
    word = []
    while any(tapes):
        allowed = [b for b in HOMES if all(t.startswith(emit(s, b))
                   for t, s in zip(tapes, states, strict=True))]
        b, = allowed
        word.append(b)
        assert any(emit(s, b) for s in states)
        for j, s in enumerate(states):
            tapes[j] = tapes[j][len(emit(s, b)):]
            states[j] = M[s][b]
    return tuple(word)


def proof():
    assert HOMES == (0, 7, 33, 65) and len(set(STARTS)) == 9
    for w, count in zip(PREFIXES, (0, 0, 1, 0, 2, 1, 1, 2, 1), strict=True):
        s = START
        receipts = 0
        for b in w:
            receipts += sum(c >= 3 for c in emit(s, b))
            s = M[s][b]
        assert receipts == count
    shift = FIVE["translate"]()
    pairs = list(combinations(HOMES, 2))
    for s in OPEN:
        for a, b in pairs:
            ab = emit(s, a) + emit(M[s][a], b)
            ba = emit(s, b) + emit(M[s][b], a)
            assert (ab != ba) == conflict(s, a, b)
            assert M[M[s][a]][b] == M[M[s][b]][a]
            assert any(conflict(shift[t, s], a, b) for t in STARTS)

    # A single word gives hidden swaps against any choice of seven further starts.
    rows = A["records"](WORD)
    assert len({(s, b) for s, b, _ in rows}) == len(WORD) == 216
    assert A["histogram"](WORD) == Q
    assert WORD[19:21] == (65, 33) and rows[19][0] == (1, 0, 1, 0)
    cases = [(s, a, b) for s in OPEN for a, b in pairs if a != 0
             and FIVE["disjoint"](s, a, b)]
    places = {(s, *sorted((a, b))): i
              for i, ((s, a, _), (_, b, _)) in enumerate(zip(rows, rows[1:]))}
    assert len(cases) == 102
    for key in cases:
        i = places[key]
        swapped = WORD[:i] + WORD[i:i+2][::-1] + WORD[i+2:]
        assert A["histogram"](swapped) == Q

    covers = {t: sum(1 << j for j, (s, a, b) in enumerate(cases)
                     if conflict(shift[t, s], a, b)) for t in OPEN}
    assert covers[START] == 0
    cap = max(m.bit_count() for m in covers.values())
    assert cap == 24

    def possible(left, budget):
        if not left:
            return True
        if left.bit_count() > cap * budget:
            return False
        first = left & -left
        return any(possible(left & ~m, budget-1)
                   for m in covers.values() if m & first)

    assert not possible((1 << len(cases))-1, 7)
    print("Nine starts cover 324 comparisons. Seven additions miss a swap among 102.")
    check([[project(t, w) for t in STARTS] for w in (WORD, PARTNER)])


def check(trials):
    x, y = trials
    assert x[:8] == y[:8] and x[8] != y[8]
    for books, expected in zip(trials, (WORD, PARTNER), strict=True):
        assert all(len(tape) == 270 and sum(c >= 3 for c in tape) == 108 for tape in books)
        result = decode(books)
        assert result == expected
        assert all(project(t, result) == tape for t, tape in zip(STARTS, books, strict=True))
    assert x[8][:19] == y[8][:19]
    assert sum(c >= 3 for c in x[8][:19]) == 9
    assert (x[8][19], y[8][19]) == (3, 4)
    assert F["PANEL"]["incoming"]["0"][:2] == [65, 33]
    print("Ninth preparation, entry 20 after nine receipts. Next sender 65 or 33.")


def acquire_program(bank, word):
    warm = list(bank["F"]["WARM"])
    assert warm == [7, 7, 33, 33, 65, 65]
    return [bank["acquire"](warm + list(prefix) + list(word)) for prefix in PREFIXES]


def acquire():
    bank = run_path(str(E["EX"] / "acquire.py"))["BANK"]
    data = [acquire_program(bank, w) for w in (WORD, PARTNER)]
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


def verify():
    proof()
    if sys.argv[1:] == ["--proof"]:
        return
    target = HERE / "hub.json.gz"
    if sys.argv[1:]:
        raw = acquire()
        print(sha256(raw).hexdigest(), flush=True)
        if sys.argv[1:] == ["--record"] and not target.exists():
            with target.open("xb") as stream:
                stream.write(compress(raw, mtime=0))
        assert raw == decompress(target.read_bytes())
    raw = decompress(target.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    programs = json.loads(raw)
    r = A["A"]["P"]["PASS"]["LOC"]["R"]
    trials = []
    for banks in programs:
        books = []
        for bank, prefix in zip(banks, PREFIXES, strict=True):
            opening = r["book"](r["WARM"] + tuple(HOMES.index(u) for u in prefix))
            start = opening["books"][0]
            tape = bank["books"][0]
            assert tape.startswith(start)
            books.append(bytes.fromhex(tape[len(start):]))
        trials.append(books)
    check(trials)
    # Consult the other three readers and acquisition controls only after decoding.
    for books, banks in zip(trials, programs, strict=True):
        recovered = decode(books)
        for bank, prefix in zip(banks, PREFIXES, strict=True):
            lab = r["book"](r["WARM"] + tuple(HOMES.index(u) for u in prefix+recovered))
            assert all(lab[k] == bank[k] for k in ("books", "funding", "collector", "cuts"))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--proof"], ["--record"], ["--acquire"]):
        raise SystemExit("Enable assertions. --record writes only a missing archive.")
    verify()
