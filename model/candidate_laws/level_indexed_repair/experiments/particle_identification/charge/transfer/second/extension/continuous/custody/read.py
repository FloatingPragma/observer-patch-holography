"""Check matched custody, bilateral prices and Y's signed comparison on local clocks."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREV = run_path(str(HERE.parent / "read.py"))
contacts, working, panel = (PREV[k] for k in ("contacts", "working", "panel"))
Y, IN, O, P, M = (PREV[k] for k in ("Y", "IN", "OUT", "P", "M"))
SOURCES = PREV["SOURCES"]
DOSES = (0, 1, 6, 12, 24, 48)
MODES = ("retained", "withdrawn", "local-refill", "early-divert", "late-divert",
         "double-divert", "gap", "gap-refill", "held", "held-relay", "held-relay-empty")


@cache
def payers(u, reverse):
    return sorted(filter(working, contacts(u)), reverse=bool(reverse))


def traffic_in(books, reverse):
    issued, received, credits = Counter(), Counter(), Counter()
    for name, code in books.items():
        u = int(name)
        for k in bytes.fromhex(code):
            assert k < 6
            if k < 3:
                issued[u, contacts(u)[k]] += 1
            else:
                received[payers(u, reverse)[k - 3], u] += 1
                credits[u] += 1
    assert {(u, v): n for (u, v), n in issued.items() if working(v)} == received
    return issued, credits


def ordinary(initial, dose, reverse):
    # Inputs are inferred from the earlier bilateral tickets and independent
    # held task prices. Every other station starts truly empty, on door zero.
    stock = Counter({u: n for u, (n, h) in initial.items()})
    hand = Counter({u: h for u, (n, h) in initial.items()})
    stock[Y] += dose
    log = defaultdict(bytearray)
    lane, quiet = Y % 2, 0
    while quiet != 2:
        inbox = defaultdict(list)
        sent = False
        for u in sorted(u for u, n in stock.items() if u % 2 == lane and n > 1):
            for _ in range(min(3, stock[u] - 1)):
                k = hand[u]
                v = contacts(u)[k]
                log[u].append(k)
                stock[u] -= 1
                hand[u] = (k + 1) % 3
                if working(v):
                    inbox[v].append(u)
                sent = True
        for v, incoming in inbox.items():
            stock[v] += len(incoming)
            slots = sorted(payers(v, reverse).index(u) for u in incoming)
            log[v].extend(3 + slot for slot in slots)
        quiet = 0 if sent else quiet + 1
        lane = 1 - lane
    return {str(u): w.hex() for u, w in log.items()}, stock, hand


def directions(case, dose):
    raw = case["trials"][str(dose)]["books"].get(str(Y), "")
    return tuple(1 if w < 3 else -1 for w in bytes.fromhex(raw))


def standard_dates(cases, mode):
    # Only the two signed standards enter this construction.
    standards = [[cases[f"{r}/{s}/{mode}"] for r in (0, 1)] for s in SOURCES[:2]]
    short = max(len(directions(c, 12)) for pair in standards for c in pair)
    positive, negative = [[directions(c, 24) for c in pair] for pair in standards]
    matches = [i for i in range(min(map(len, positive + negative)))
               if all(x[i] == 1 for x in positive) and all(x[i] == -1 for x in negative)]
    return matches[0], next(i for i in matches if i >= short)


def main():
    archive = PREV["prior"]["book"](HERE / "books.json.gz")
    earlier = PREV["prior"]["book"](HERE.parent / "books.json.gz")
    cases = archive["cases"]
    assert set(cases) == {f"{r}/{s}/{m}" for r, s, m in product(range(2), SOURCES, MODES)}
    for reverse, roster in enumerate(archive["rosters"]):
        for key, (near, order) in roster.items():
            assert tuple(near) == contacts(int(key)) and order == payers(int(key), reverse)
        for s, mode in product(SOURCES, MODES):
            case = cases[f"{reverse}/{s}/{mode}"]
            gap = mode.startswith("gap")
            original = earlier["cases"][f"{reverse}/{'gap' if gap else 'open'}/{s}"]
            old_roster = earlier["rosters"][reverse]
            cold = panel(original["cold"], old_roster, Counter(), Counter())
            base = {u: list(row) for u, row in cold.items()}
            science = defaultdict(str)
            n = 0 if mode.startswith("held") else 14 if gap else 15
            for cut in original["cuts"][:n]:
                for name, raw in cut["entries"].items():
                    science[name] += raw
            assert case["arrival"] == dict(science)
            traffic, credits = traffic_in(science, reverse)
            base[s][0] += int(not mode.startswith("held"))
            for (u, v), amount in traffic.items():
                base[u][0] -= amount
                base[u][1] = (base[u][1] + amount) % 3
                base[v][0] += amount
            assert credits[Y] == int(not gap and not mode.startswith("held"))
            if mode in ("withdrawn", "early-divert", "double-divert"):
                base[Y][0] -= 1
            if mode == "gap-refill":
                base[Y][0] += 1
            # local-refill first removes and then directly admits one fresh unit.
            relay = mode in ("early-divert", "late-divert", "double-divert", "held-relay", "held-relay-empty")
            injected, received = traffic_in(case["intervention"], reverse)
            if relay:
                assert base[O] == [0, 0] and contacts(O)[0] == Y
                assert injected == {(O, Y): 1} and received == {Y: 1}
                base[O] = [1, 1]
                base[Y][0] += 1 - int(mode in ("late-divert", "double-divert", "held-relay-empty"))
                traffic += injected
                credits += received
            else:
                assert not injected
            quote = panel(case["prices"], roster, traffic, credits)
            assert all(tuple(base[u]) == row for u, row in quote.items())
            pair = PREV["price_pair"](case["prices"])
            assert pair == ((1, 1) if mode.startswith("held") else
                            ((3, 1), (1, 3), (1, 1))[SOURCES.index(s)])
            assert (pair[0]-pair[1])//2 == (0 if mode.startswith("held") else (1, -1, 0)[SOURCES.index(s)])
            assert set(map(int, case["trials"])) == set(DOSES)
            for dose in DOSES:
                trial = case["trials"][str(dose)]
                words, stocks, hands = ordinary(base, dose, reverse)
                assert words == trial["books"]
                paid, got = traffic_in(words, reverse)
                end = panel(trial["prices"], roster, traffic + paid, credits + got)
                assert all(value == (stocks[u], hands[u]) for u, value in end.items())
                if dose == 0:
                    expected = Counter()
                    if base[Y][0] == 2:
                        expected[Y,O] += 1
                        if relay:
                            expected[O,contacts(O)[1]] += 1
                    assert paid == expected
                if dose == 24 and mode in ("early-divert", "late-divert"):
                    assert PREV["price_pair"](trial["prices"]) == (1, 1)

        for s in SOURCES:
            kept, fresh, early, late = (cases[f"{reverse}/{s}/{m}"] for m in
                                         ("retained", "local-refill", "early-divert", "late-divert"))
            assert kept == fresh and early == late
        assert all(cases[f"{reverse}/{s}/held"] == cases[f"{reverse}/{SOURCES[0]}/held"]
                   for s in SOURCES)

    for training, modes, expected in (
        ("late-divert", ("early-divert", "late-divert", "double-divert"), (7, 43)),
        ("gap", ("gap", "gap-refill"), (12, 29)),
    ):
        i, j = standard_dates(cases, training)
        assert (i + 1, j + 1) == expected
        for dose in (24, 48):
            for mode, reverse in product(modes, (0, 1)):
                y = [directions(cases[f"{reverse}/{s}/{mode}"], dose) for s in SOURCES]
                assert [(w[i], w[j]) for w in y] == [(1, 1), (-1, -1), (-1, 1)]
                assert [(w[i] + w[j]) // 2 for w in y] == [1, -1, 0]
            # A held, same-priority pair agrees on every raw byte before
            # the latest date, including payer names and sides.
            assert any(
                bytes.fromhex(cases[f"{r}/{s}/{training}"]["trials"][str(dose)]["books"][str(Y)])[:j]
                == bytes.fromhex(cases[f"{r}/{t}/{training}"]["trials"][str(dose)]["books"][str(Y)])[:j]
                for r, (s, t) in product((0, 1), combinations(SOURCES, 2))
            )
    for s, r, mode, dose in product(SOURCES, (0, 1), ("held-relay", "held-relay-empty"), (24, 48)):
        w = directions(cases[f"{r}/{s}/{mode}"], dose)
        assert (w[6], w[42]) == (1, -1)
    print("396 independently reconstructed continuations; every ticket and held price agrees.")
    print("Y reads +, -, 0 at local events 7 and 43, or 12 and 29 after a missed delivery.")
    print("Fresh replacement reproduces all measured responses. With both payments diverted, the sign remains.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
