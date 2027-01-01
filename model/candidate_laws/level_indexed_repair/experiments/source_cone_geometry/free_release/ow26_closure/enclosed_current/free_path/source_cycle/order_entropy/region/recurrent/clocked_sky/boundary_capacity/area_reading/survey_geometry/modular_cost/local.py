"""Recover the buyer and terminal reading without a purchase boundary tape."""

from collections import Counter
from itertools import product
from os.path import commonprefix
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "triangle.py"))
B, W = T["B"], T["W"]
Q = B["Q"]
SITES = (0, 7, 33, 65)
CENTRE = (0,) * 6
CONTROL = (7, 7, 33, 33, 65, 65)
WARM = CONTROL
START = (0,) * 4
PREP = (0, 33, 33, 65)
ORDERS = ((65, 33), (33, 65))
DOC = HERE / "local.json.gz"


def seven():
    yield CENTRE
    for a, b, c in ((7, 65, 33), (65, 33, 7), (33, 7, 65)):
        yield (0, a, 0, b, 0, c)
        yield (a, 0, b, 0, c, 0)


def acquire():
    bank = run_path(str(HERE / "acquire.py"))["BANK"]
    assert tuple(bank["F"]["WARM"]) == WARM

    def buy(prefix, buyers, survey):
        program = [v for u in buyers for v in (u, *survey)]
        return bank["acquire"]([*WARM, *prefix, *program])

    circuit = T["plan"]()[0]
    data = [buy((), circuit, p) for p in seven()]
    data.extend(buy(PREP, payers, p) for p in (CONTROL, CENTRE) for payers in ORDERS)
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


R = run_path(str(HERE / "blind.py"))
pay, sign = R["pay"], R["sign"]


def path(s, program):
    w = b""
    for u in program:
        s, tapes, _ = pay(s, SITES.index(u))
        w += tapes[0]
    return s, w


def frame(s, u, p):
    t, tapes, end = pay(s, SITES.index(u))
    restored, w = path(t, p)
    assert restored == t
    return t, tapes[0] + w, end


def marked(t, end, counts):
    return end, tuple(
        (j, counts[end, j, (t[0] - 1) % 3, (t[SITES.index(j)] - 1) % 3])
        for j in SITES[1:]
        if j != end[0]
    )


def ambiguity(table, states, prices, transform):
    for s in states:
        seen = {}
        for i, j in product(SITES, repeat=2):
            t, a, e = table[s, i]
            u, b, f = table[t, j]
            tape = transform(a + b)
            readings = (marked(t, e, prices), marked(u, f, prices))
            if seen.setdefault(tape, readings) != readings:
                return True
    return False


def classify(states, prices):
    cases = Counter()
    winners = {}
    for n in range(1, 7):
        for p in product(SITES, repeat=n):
            if path(START, p)[0] != START:
                continue
            assert n == 6 and all(path(s, p)[0] == s for s in states)
            table = {(s, i): frame(s, i, p) for s in states for i in SITES}
            if p not in set(seven()):
                tied = any(len({table[s, i][1] for i in SITES}) < 4 for s in states)
                assert ambiguity(table, states, prices, bytes)
                cases["one" if tied else "two"] += 1
                continue
            assert p == CENTRE or ambiguity(table, states, prices, sign)
            depth = 0
            clocks = []
            for s in states:
                words = [table[s, i][1] for i in SITES]
                tests = [sign(w) if p == CENTRE else w for w in words]
                assert len(set(tests)) == 4
                for a in tests:
                    h = max(len(commonprefix([a, b])) + 1 for b in tests if b != a)
                    assert h <= len(a)
                    depth = max(depth, h)
                    clocks.append(
                        sum(a[:h]) if p == CENTRE else sum(x >= 3 for x in a[:h])
                    )
            assert depth == (8 if p[0] == 0 else 9)
            assert max(clocks) == (3 if p[0] == 0 else 4)
            winners[p] = table
    assert cases == {"one": 183, "two": 21}
    assert set(winners) == set(seven())
    return winners


def decode(tape, initial, table):
    """Only a local stream, the known start and the chosen survey enter."""
    pos = 0
    results = []
    s = initial
    while pos < len(tape):
        (i,) = [i for i in SITES if tape.startswith(table[s, i][1], pos)]
        t, w, e = table[s, i]
        results.append((i, t, e))
        pos += len(w)
        s = t
    assert pos == len(tape)
    return results


def check():
    raw = gzip.decompress(DOC.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "65e970652e21b915f2e8319f74e43870495a452b9d48e4605096a0ae7629d600"
    )
    if sys.argv[1:]:
        assert acquire() == raw
    banks = json.loads(raw)
    panel, _, _, states, _ = Q["census"]()
    assert len(states) == 54 and START in states
    prices = R["certify"]()[-1]
    winners = classify(states, prices)
    assert path(START, WARM) == (START, bytes((3, 0, 4, 1, 5, 2)))

    def verify(bank, p, prefix=()):
        start, warm = path(START, WARM + prefix)
        # No funding list, grants per site, cuts, number of rounds or other tapes.
        local = bytes.fromhex(bank["books"][0])[len(warm) :]
        view = sign if p == CENTRE else bytes
        table = {k: (t, view(w), e) for k, (t, w, e) in winners[p].items()}
        answers = decode(view(local), start, table)
        buyers = [u for u, t, e in answers]
        forecast = R["book"](
            tuple(
                SITES.index(v)
                for v in (*WARM, *prefix, *(v for u in buyers for v in (u, *p)))
            )
        )
        assert forecast == bank
        return answers

    for bank, p in zip(banks[:7], seven(), strict=True):
        events = verify(bank, p)
        assert len(events) == 216 and [a[0] for a in events] == T["plan"]()[0]
        assert len(set(events)) == 216
        openings = [START] + [v for _, v, _ in events[:-1]]
        assert set(zip(openings, (u for u, _, _ in events), strict=True)) == set(
            product(states, SITES)
        )
    archive = W["QUERY"]["read_book"](HERE / "books.json.gz")
    assert len(archive) == 4
    for arm in archive.values():
        events = verify(arm["surveyed"], CENTRE, CENTRE)
        assert len(events) == 864
        wallet = tuple(SITES.index(u) for u, _, _ in events)
        assert R["book"](R["WARM"] + wallet) == arm["ordinary"]
        actual = list(W["G"]["routes"](panel, arm["ordinary"]))[len(WARM) :]
        for (_, s, e), (_, end, last) in zip(events, actual, strict=True):
            assert marked(s, e, prices) == marked(
                tuple((v + 1) % 3 for v in last), end, prices
            )
    assert path(START, WARM + PREP)[0] == (0, 1, 0, 2)
    assert banks[7]["books"][0] == banks[8]["books"][0]
    assert sign(bytes.fromhex(banks[9]["books"][0])) != sign(
        bytes.fromhex(banks[10]["books"][0])
    )
    for k, order in enumerate(ORDERS):
        targets = verify(banks[9 + k], CENTRE, PREP)
        assert tuple(u for u, t, e in targets) == order
        for bank in [banks[7 + k], banks[9 + k]]:
            science = list(W["G"]["routes"](panel, bank))[len(WARM) + len(PREP) :: 7]
            assert [
                (a[0], tuple((v + 1) % 3 for v in last), e) for a, e, last in science
            ] == targets
            _, e, last = science[k]
            assert e == (65, 2)
            assert prices[e, 33, last[0], last[2]] == (10, 7)[k]
    print(
        "211 restoring surveys. Seven recover every buyer. Only one works on signs. Price control 10 vs 7."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire to repeat the eleven banks.")
    check()
