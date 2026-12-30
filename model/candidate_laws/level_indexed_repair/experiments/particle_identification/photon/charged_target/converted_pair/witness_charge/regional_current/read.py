"""Recover a four-site work footprint from six listening stations on two apertures."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPT = run_path(str(HERE.parents[1] / "opened_x_read.py"))
load, peers, slot = (OPT[k] for k in ("load", "peers", "SLOT"))
X, D, L, R = 32676889, 32676894, 32676876, 32676866
CORE = (X, D, L, R)
LEAVES = CORE[1:]
EXITS = sorted({v for leaf in LEAVES for v in peers(leaf)} - {X})
SUBJECTS = (*CORE, *EXITS)
ORIGIN = {(v, slot(u, v)): u for u in CORE for v in peers(u)}
DOSES = {
    "zero": [],
    "X": [X],
    "D": [D],
    "L": [L],
    "R": [R],
    "threeX": [X] * 3,
    "leaves": list(LEAVES),
}


def prices(rows):
    panel = {str(u): row for u, row in zip(CORE, rows, strict=True)}
    return OPT["PRICED"](panel, CORE)


def census(book, state, extra):
    assert set(book) == {"open", "held"}
    result = {}
    for mount, workers, shape in (
        ("open", CORE, (18, 3, 1)),
        ("held", LEAVES, (3, 3, 3)),
    ):
        outputs, endpoints = Counter(), Counter()
        for (left, right, central), words in zip(
            product(*(range(k) for k in shape)), book[mount], strict=True
        ):
            grants = Counter(
                [*workers] * 4 + [L] * left + [R] * right + [D] * central + list(extra)
            )
            sent, got, final = Counter(), Counter(), {}
            for u, encoded in zip(SUBJECTS, words, strict=True):
                if u in CORE:
                    stock, door = state[u]
                    stock += grants[u]
                for b in bytes.fromhex(encoded):
                    if b < 3:
                        assert u in workers and stock >= 2 and b == door
                        v = peers(u)[b]
                        sent[u, v] += 1
                        stock -= 1
                        door = (door + 1) % 3
                    else:
                        v = ORIGIN[u, b]
                        got[v, u] += 1
                        if u in CORE:
                            stock += 1
                        else:
                            outputs[u] += 1
                if u in workers:
                    assert stock == 1
                    final[u] = door
            assert sent == got
            endpoints[tuple(final[u] for u in workers)] += 1
        count = len(book[mount])
        assert set(endpoints.values()) == {1} and len(endpoints) == count
        result[mount] = endpoints, tuple(F(outputs[u], count) for u in EXITS)
    return result


def excess(measurement, zero):
    result = {}
    for mount in zero:
        ends, counts = measurement[mount]
        ref, base = zero[mount]
        assert ends == ref
        result[mount] = tuple(x - y for x, y in zip(counts, base, strict=True))
    return result


def footprint(report):
    gross = sum(report["open"])
    held = report["held"]
    shares = [
        F(3, 2) * sum(held[EXITS.index(v)] for v in peers(u) if v != X) for u in LEAVES
    ]
    return (gross - sum(shares), *shares)


def theory(credits):
    # Each held leaf pays 1/3 to each of its two exterior listeners. From an
    # open X the six have equal 1/6 counts; a leaf sends the remaining 1/3 there.
    central, *leaves = credits
    reached_x = central + F(sum(leaves), 3)
    theory = {k: [0] * 6 for k in ("open", "held")}
    for u, q in zip(LEAVES, leaves, strict=True):
        for v in peers(u):
            if v != X:
                j = EXITS.index(v)
                theory["held"][j] = F(q, 3)
                theory["open"][j] = F(q, 3) + reached_x / 6
    return {k: tuple(v) for k, v in theory.items()}


def check_further_grants(baseline):
    """Every source permutes the observed terminal doors and has a fixed mean exit."""
    for mount, workers in (("open", CORE), ("held", LEAVES)):
        states = baseline[mount][0]
        for source in CORE:
            ends, exits = Counter(), Counter()
            for start in states:
                doors = dict(zip(workers, start, strict=True))
                at = source
                seen = set()
                while at in workers:
                    # A single new unit encounters exactly one payable station.
                    step = (at, tuple(doors[u] for u in workers))
                    assert step not in seen
                    seen.add(step)
                    door = doors[at]
                    doors[at] = (door + 1) % 3
                    at = peers(at)[door]
                if at != X:
                    assert at in EXITS
                    exits[at] += 1
                ends[tuple(doors[u] for u in workers)] += 1
            assert ends == states
            column = tuple(F(exits[v], len(states)) for v in EXITS)
            assert column == theory(tuple(F(u == source) for u in CORE))[mount]


def main():
    assert len(EXITS) == 6 and set(peers(X)) == set(LEAVES)
    data = load(HERE / "books.json.gz")
    assert data["watch"] == list(SUBJECTS)
    reference, predictions = {}, {}
    for tag, row in data["standards"].items():
        initial = prices(row["prices"])
        assert [initial[u][0] for u in CORE] == [0, 1, 1, 1]
        assert tag == "".join(str(initial[u][1]) for u in CORE)
        assert set(row["read"]) == set(DOSES)
        base = census(row["read"]["zero"], initial, [])
        reference[tag] = base
        check_further_grants(base)
        tests = {}
        for name, funds in DOSES.items():
            observed = excess(census(row["read"][name], initial, funds), base)
            target = tuple(F(funds.count(u)) for u in CORE)
            assert observed == theory(target) and footprint(observed) == target
            tests[name] = observed
        for leaf in ("D", "L", "R"):
            prediction = tuple(
                3 * (o - h)
                for o, h in zip(tests[leaf]["open"], tests[leaf]["held"], strict=True)
            )
            assert prediction == (F(1, 6),) * 6
            assert prediction == tests["X"]["open"]
            predictions[tag] = prediction
        assert tests["threeX"]["open"] == tests["leaves"]["open"] == (F(1, 2),) * 6
        assert (
            tests["threeX"]["held"] == (0,) * 6
            and tests["leaves"]["held"] == (F(1, 3),) * 6
        )
    original = load(HERE.parents[1] / "paired_star.json.gz")["trials"]
    ending = load(HERE.parents[1] / "opened_x.json.gz")["flights"]
    names = {f"{s}/{k}" for s in (1, -1) for k in ("flight", "last", "divert", "blank")}
    assert set(data["science"]) == names
    for key, row in data["science"].items():
        turn, case = key.split("/")
        source = "flight" if case == "divert" else case
        landing = OPT["N"] if case == "divert" else X
        orig = original[f"{turn}/{source}"]
        prefix = bytes.fromhex(orig["prefixes"]["final" if case == "blank" else "at_D"])
        cut = ending[f"{turn}/{source}/{landing}"]
        if case != "blank":
            assert cut["pay"] == OPT["ticket"](D, landing)
            prefix += bytes(cut["pay"][2:])
        assert sha256(prefix).hexdigest() == row["prefix"]
        initial = prices(row["prices"])
        assert row["ref"] == "".join(str(initial[u][1]) for u in CORE)
        assert {str(u): row["prices"][j] for j, u in enumerate(CORE)} == {
            str(u): cut["after"][str(u)] for u in CORE
        }
        observed = excess(census(row["read"], initial, []), reference[row["ref"]])
        expected = (F(case in ("flight", "last")), 0, 0, 0)
        assert observed == theory(expected) and footprint(observed) == expected
        if case in ("flight", "last"):
            assert observed["open"] == predictions[row["ref"]]
    print(
        "At six exterior listening doors: single captured X (1/6 each open, 0 each held);"
    )
    print(
        "three X and one per leaf (1/2 each open), separated by 0 versus 1/3 each held."
    )
    print(
        f"{len(names)} optical, short, diverted and dark cuts; {len(reference)} matched door references."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
