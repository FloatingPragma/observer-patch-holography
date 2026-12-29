"""Pair every ticket up to exterior escape or the first answering ring observer."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
PRED = run_path(str(HERE / "forecast.py"))
RING, GATES = PRED["RING"], PRED["EXTERIOR"]
FREE = PRED["RES"].parents[1]
LAB = run_path(str(FREE / "read.py"))


def unshuttered(seed=1501, placement=0, archive=None):
    source = LAB["site_books"](seed, placement)
    observe = LAB["Reader"](source)
    totals = Counter()
    shortest = None
    if archive is None:
        archive = LAB["load"](FREE / "books.json.gz")
    flights = archive[f"{seed}/{placement}"]["flights"]
    assert len(flights) == 64
    for shot, frame in enumerate(flights, 1):
        path, tickets = observe.read(frame, 47)
        leaving = None
        for j, (a, b) in enumerate(zip(path, path[1:])):
            if a in RING and b not in RING:
                assert leaving is None and b == GATES[RING.index(a)]
                leaving = j
            if b in RING and a not in RING:
                assert leaving is not None and a == GATES[RING.index(b)]
                old = path[leaving]
                totals[old, b] += 1
                if old != b:
                    visit = (
                        j + 1 - leaving,
                        shot,
                        tuple(path[leaving : j + 2]),
                        tickets[leaving][1][2],
                        tickets[j][2][2],
                    )
                    if shortest is None or visit < shortest:
                        shortest = visit
                leaving = None
        assert path[-1] not in source and leaving is not None
        totals[path[leaving], None] += 1
    assert shortest is not None and sum(totals[h, None] for h in RING) == 64
    return shortest, totals


def audit():
    # Forecast precedes acquisition. The full contacts give a conservative
    # rotor remainder bound independent of starting doors at finite dose.
    empirical, fields = PRED["forecast"]()
    books = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(books) == {"1501/0", "1502/3"}
    results = {}
    for prep, campaigns in books.items():
        seed, place = map(int, prep.split("/"))
        source = LAB["site_books"](seed, place)
        for mode, donors in campaigns.items():
            assert set(donors) == set(map(str, GATES))
            for gate in GATES:
                reader = LAB["Reader"](source)
                contacts = Counter()
                runs = donors[str(gate)]
                assert len(runs) == 512
                for n, raw in enumerate(runs, 1):
                    path, legs = reader.read(raw, gate)
                    assert len(legs) > 0 and not set(path[:-1]).intersection(RING)
                    if mode == "closed":
                        assert len(legs) == 1
                    last = path[-1]
                    if last in RING:
                        assert (
                            path[-2] == GATES[RING.index(last)]
                            and legs[-1][2][0] == last
                        )
                        contacts[last] += 1
                    elif mode == "open":
                        assert last not in source and legs[-1][2] is None
                        contacts["drain"] += 1
                    else:
                        assert last in source and legs[-1][2][0] == last
                        contacts["parked"] += 1
                    if n in (64, 512):
                        assert sum(contacts.values()) == n
                        panel = [contacts[h] for h in RING]
                        if mode == "open":
                            for i, count in enumerate(panel):
                                lo, hi = PRED["limits"](fields[i], gate, n)
                                assert lo <= count <= hi
                        else:
                            assert all(
                                v == 0 for i, v in enumerate(panel) if GATES[i] != gate
                            )
                            assert abs(3 * panel[GATES.index(gate)] - n) <= 2
                        results[prep, mode, gate, n] = [*panel, n - sum(panel)]
    first, flows = unshuttered()
    held = LAB["load"](FREE / "held-books.json.gz")
    campaigns = [flows] + [unshuttered(1503, m, held)[1] for m in range(16)]
    errors = []
    for flow in campaigns:
        launches = [sum(v for (a, _), v in flow.items() if a == h) for h in RING]
        observed = [sum(v for (_, b), v in flow.items() if b == h) for h in RING]
        assert sum(launches) == sum(observed) + 64
        for i, (bounds, rotor_tail) in enumerate(fields):
            est = sum(n * bounds[g][0] for n, g in zip(launches, GATES, strict=True))
            rad = sum(n * bounds[g][1] for n, g in zip(launches, GATES, strict=True))
            assert abs(observed[i] - est) <= rotor_tail + rad
            forecast = sum(n * v for n, v in zip(launches, empirical[i], strict=True))
            errors.append(abs(forecast - observed[i]))
    assert len(errors) == 102
    return results, first, flows, empirical, max(errors)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows, first, flows, empirical, free_error = audit()
    print(
        "Maximum aggregate receiver-count error on the 17 free cohorts:",
        float(free_error),
    )
    print("Shortest actual cross-return", first)
    print(
        "Original 64 free releases: same gate / other gate / registered sink",
        [
            sum(v for (a, b), v in flows.items() if pred(a, b))
            for pred in (
                lambda a, b: a == b,
                lambda a, b: b is not None and a != b,
                lambda a, b: b is None,
            )
        ],
    )
    for prep in ("1501/0", "1502/3"):
        for gate in GATES:
            row = rows[prep, "open", gate, 512]
            print(prep, gate, row)
    for n in (64, 512):
        err = max(
            abs(F(rows[prep, "open", g, n][i], n) - empirical[i][j])
            for prep in ("1501/0", "1502/3")
            for j, g in enumerate(GATES)
            for i in range(6)
        )
        print(
            "Max deviation from 512-grant inside-only forecast at dose", n, float(err)
        )
