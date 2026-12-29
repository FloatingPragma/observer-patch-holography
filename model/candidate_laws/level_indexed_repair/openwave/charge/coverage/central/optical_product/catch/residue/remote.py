"""Full fourth-listener books on the line and the two larger chambers."""

from itertools import product
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
THREE = run_path(str(HERE / "read.py"))
PRED, LAB, SIDE = (THREE[k] for k in ("PRED", "LAB", "SIDE"))
ARM, CENTRES, dose, add = (PRED[k] for k in ("ARM", "CENTRES", "dose", "add"))
peers, priced, slot, load = (LAB[k] for k in ("peers", "priced", "slot", "load"))
PROBE = run_path(str(LAB["OPT"] / "b_probe_read.py"))
RECEIVER, K = 32670725, 32670726
T, B, D, X, R, N, Z = (CENTRES[k] for k in "TBDXRNZ")
assert set(peers(RECEIVER)) & set(ARM) == {R} and K in peers(RECEIVER)
assert not set(peers(K)).intersection(ARM)
HIT, CLOSE = slot(R, RECEIVER), slot(K, RECEIVER)
assert HIT != CLOSE
EQUAL = "X" * 15 + "B" * 31, "D" * 46
PAIRS = [
    ("DDD", "B" * 8),
    ("XXXBBB", "D" * 8),
    ("XXX", "DDDDDBBBBB"),
    EQUAL,
    ("NNN", "D"),
]
MENU = {"", "B", "D", "X"}.union(*PAIRS)
REFERENCE = load(HERE / "books.json.gz")["groups"]["X"]


def score(label):
    assert set(label) <= set("XDB")
    return 3 * label.count("X") + label.count("D")


def simulate(before, workers, setup, drive, length):
    stock = {u: before[u][0] for u in workers}
    doors = {u: before[u][1] for u in workers}

    def pay(letters):
        count = 0
        for c in letters:
            if CENTRES[c] in stock:
                stock[CENTRES[c]] += 1
        while max(stock.values()) > 1:
            for u in workers:
                while stock[u] > 1:
                    v = peers(u)[doors[u]]
                    stock[u] -= 1
                    doors[u] = (doors[u] + 1) % 3
                    if v in stock:
                        stock[v] += 1
                    count += int(v == RECEIVER)
        assert all(k == 1 for k in stock.values())
        return count

    first = pay(setup)
    opening = tuple(doors.values())
    tests = tuple(pay(drive) for _ in range(length))
    return first, opening, tests


def answers(word):
    parts = bytes.fromhex(word).split(bytes([CLOSE]))
    assert parts[-1] == b"" and all(all(k == HIT for k in p) for p in parts)
    return tuple(map(len, parts[:-1]))


def check_side(side):
    earlier = load(HERE.parent / "parity.json.gz")
    assert set(side) == {"held", "working"}
    for name, arm in side.items():
        held = name == "held"
        assert arm["opening"] == earlier["opening"]
        refs = load(HERE.parent / "bridge.json.gz")["held"] if held else earlier
        measure = SIDE["train"](refs["records"], held)
        assert set(arm["records"]) == MENU - {"NNN"}
        for k, row in arm["records"].items():
            SIDE["replay"](arm["opening"], row, k, held=held)
            assert measure(row) == score(k)


def check_remote():
    data = load(HERE / "remote.json.gz")
    check_side(data["side"])
    specs = load(PROBE["HERE"] / "b_probe.json.gz")["probes"]
    assert set(data["probes"]) == {"0", "21"}
    assert all(REFERENCE["before"][u] == v for u, v in data["before"].items())
    before = priced(data["before"], (T, B, D, X, R, N))
    assert all(n == int(u != N) for u, (n, k) in before.items())
    for mode, core, period, ends in (
        ("line", "TBDXR", 144, (1, 55)),
        ("branch", "TBDXRN", 368, (1, 47)),
    ):
        spec = specs[mode]
        workers = tuple(CENTRES[k] for k in core)
        assert spec == dict(workers=list(workers), period=period, warm=21)
        weights = PROBE["model"](workers, period, ends)
        PROBE["recurring"](spec, weights, RECEIVER)
        if mode == "line":
            assert [weights[u] % 3 for u in (X, D, B)] == [0, 2, 0]
        for warm, books in data["probes"].items():
            assert set(books) == MENU

            def wave(label):
                return PROBE["pattern"](books[label][mode], RECEIVER, K, spec)

            base = wave("")
            after = {}
            for label, record in books.items():
                first, opening, bits = simulate(
                    before,
                    workers,
                    core + "T" * int(warm) + label,
                    "T",
                    21 + 2 * period,
                )
                report = record[mode]
                assert report["before"] == 0 and report["gate"] == first + 1
                assert answers(report["word"]) == bits
                after[label] = (first, opening)
                advance = PROBE["shift"](base, wave(label))
                assert advance == sum(weights[CENTRES[k]] for k in label) % period
                if mode == "line" and label != "NNN":
                    assert advance % 3 == -score(label) % 3
            for i, (a, b) in enumerate(PAIRS):
                tie = mode == "branch" or i == 0
                assert (books[a][mode] == books[b][mode]) == tie
                assert (after[a] == after[b]) == tie
    print(
        "O, 144 and 368: all full books replayed, with and without extra T. Earlier scores on the equal-cost tie:",
        *[score(s) for s in EQUAL],
    )


def check_minimum():
    # Same setup + warmup R count and same doors after warmup imply
    # zero extra turns at R. Solve the full-turn balances, then test
    # the two sharp cost cutoffs without enumerating pairs of batches.
    short = set()
    equal = set()
    for x, d, b in product(range(-46, 47), repeat=3):
        if (x, d, b) <= (0, 0, 0) or 55 * x + 24 * d + 9 * b:
            continue
        n = max(sum(max(0, i) for i in signs) for signs in ((x, d, b), (-x, -d, -b)))
        if n > 46:
            continue
        if n <= 8:
            short.add((x, d, b))
        if x + d + b == 0:
            equal.add((x, d, b))
    assert short == {(0, 3, -8), (3, -8, 3)}
    assert equal == {(15, -46, 31)}


def give(s, letters):
    hits = 0
    for c in letters:
        s, v = add(s, c)
        hits += int(v == RECEIVER)
    return s, hits


def period(s, drive):
    z = s
    bits = []
    for _ in range(120):
        z, v = add(z, drive)
        bits.append(int(v == RECEIVER))
    assert z == s and sum(bits) == {"T": 1, "R": 46}[drive]
    return tuple(bits)


def check_restored():
    data = load(HERE / "restore.json.gz")
    before = priced(data["before"], (*ARM, K))
    assert before[K][0] == 1
    assert all(data["before"][str(u)] == REFERENCE["before"][str(u)] for u in ARM)
    state = priced(REFERENCE["opening"], (*ARM, THREE["PILOTS"]["X"]))
    start = tuple(state[u][1] for u in ARM)
    states = PRED["steady"]()[0]
    # Assign dates from the previous listeners, without any O record.
    dated = {s: {c: PRED["pattern"](s, c) for c in "XBN"} for s in states}
    shared = PRED["common"](dated.values())
    labels = {s: PRED["one_class"](shared, row) for s, row in dated.items()}
    ids = {labels[dose(start, "D" * i)]: i for i in range(15)}
    positions = {s: ids[c] for s, c in labels.items()}
    assert len(ids) == 15
    assert all(give(s, "DDD") == give(s, "B" * 8) for s in states)
    assert all(give(s, "D" * 15) == (s, 1) for s in states)

    def report(key):
        s, n = give(start, key)
        return n, period(s, "T")

    for k in range(15):
        assert report("XDD" + "D" * k) == report("XXB" + "D" * k)
    decode = {}
    for s in states:
        word = period(s, "R")
        assert decode.setdefault(word[:119], positions[s]) == positions[s]
    assert len(decode) == 540

    menu = {"", "D", "B", "X", "XDD", "XXB", "DBBBBB", "DDBB"}.union(*PAIRS[:2], EQUAL)
    assert set(data["books"]) == {"T", "R"}
    for drive, books in data["books"].items():
        assert set(books) == menu
        for key, raw in books.items():
            setup, s, tests = simulate(before, ARM, "NZDDD" + key, drive, 240)
            assert s == dose(start, key)
            assert answers(raw) == (setup, *tests)
            assert tests == period(s, drive) * 2
            if drive == "R":
                w = decode[answers(raw)[1:120]]
                assert w == positions[s] and (w - score(key)) % 3 == 0
        assert books["DDD"] == books["B" * 8]
        assert (books["XDD"] == books["XXB"]) == (drive == "T")
    books = data["books"]["R"]
    assert books[EQUAL[0]] != books[EQUAL[1]]
    a, b = (answers(books[key]) for key in ("DBBBBB", "DDBB"))
    assert a[:119] == b[:119] and a[119:121] == (1, 0) and b[119:121] == (0, 1)
    assert decode[a[1:120]] == 1 and decode[b[1:120]] == 14
    print(
        "O with seven workers: T hides 5 versus 6. R distinguishes 1 from 14 at question 119."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check_remote()
    check_minimum()
    check_restored()
    deck = json.loads((HERE / "remote_replay.json").read_text())
    assert deck["id"] == "remote-listener" and deck["rows"] == ["OW-01", "OW-12"]
    assert [[v["value"] for v in r["values"]] for r in deck["frames"]] == [
        ["2", "0", "3"],
        ["9", "8", "1"],
        ["46", "45, 46"],
        ["119", "15", "3"],
    ]
    assert all(r["evidence"] == "REMOTE.md" for r in deck["frames"])
