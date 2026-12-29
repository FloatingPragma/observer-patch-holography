"""Two local reply counts and the compensating work in the bypass."""

from collections import Counter
import gzip
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "read.py"))
runs = run_path(str(HERE / "routes.py"))
PATH, CREDITS = runs["PATH"], runs["CREDITS"]


def missing(a, u, paid):
    unpaid = set(a.near[u]) - set(paid)
    assert len(unpaid) <= 1
    return int(unpaid.pop()) if unpaid else None


def bypass(a, books, case, skip, use):
    """Match the two branches to a common first payment from the reflector."""
    events = {}
    for u, cut in ((7134, 837), (7129, 840), (7131, 840), (7106, 843), (6725, 846)):
        payers, jobs, witnessed = reader["volley"](a, books, u, cut, use)
        if u == 7134:
            assert witnessed[7133] == (833, 835)
        if u in (7129, 7131):
            assert reflected[u] == (837, 840)
        if u == 7134:
            reflected = witnessed
        if u == 7129:
            assert witnessed[7106] == (840, 843)
        if u == 7106:
            assert witnessed[6725] == (843, 846)
        events[u] = (missing(a, u, payers), missing(a, u, jobs))
    pulse = skip == 7134
    turned = case in ("turn", "spare", "through", "away")
    receiver = 7129 if turned else 7131 if case == "other" else 7133
    assert events[7134] == ((7133, receiver) if pulse else (None, None))
    assert events[7131] == (7134 if pulse and receiver == 7131 else None, None)
    transit = pulse and case in ("through", "away")
    assert events[7129] == (7134 if pulse and turned else None, 7106 if transit else None)
    assert events[7106] == ((7129, 7111 if case == "through" else 6725)
                            if transit else (None, None))
    assert events[6725][0] == (7106 if pulse and case == "away" else None)
    # What is left at 7129 above the parked unit after its purchases?
    stop = 840 + (3 if events[7129][0] is None else 2) + (2 if transit else 3)
    spare = int(a.stock[7129]) - 1 + 2 * sum((w & 7) >= 3 for w in books[7129][:stop]) - stop
    assert spare == max(0, int(a.stock[7129]) - 1 - int(pulse and turned))
    return spare


def check(raw):
    results, use_by_design, prefixes = {}, {}, {}
    for design, a, books in runs["unpack"](raw):
        case, skip, reverse = design
        first, use = reader["measure"](a, books, PATH, CREDITS)
        unused = bypass(a, books, case, skip, use)
        for i, (payers, jobs) in enumerate(first):
            u = PATH[i]
            v = PATH[i-1] if i else 7133
            assert missing(a, u, payers) == (v if skip == 7108 else None)
            if i + 1 < len(PATH):
                assert (PATH[i+1] not in jobs) == (skip == 7108)
        code = ["2" if skip == 7108 else "3"] * len(PATH)
        if skip != 7108:
            second, additional = reader["measure"](a, books, PATH, [c + 3 for c in CREDITS])
            use = {u: max(use[u], additional[u]) for u in use}
            for i, (payers, jobs) in enumerate(second):
                u = PATH[i]
                via = PATH[i-1] if i else 7133
                if case == "through" and u == 7111:
                    via = 7106
                late = skip == 7134 and (case in ("original", "return")
                                         or (case == "through" and i > 0))
                assert missing(a, u, payers) == (via if late else None)
                if i + 1 < len(PATH):
                    assert (PATH[i+1] not in jobs) == late
                code[i] += str(len(payers))
                if skip == 7134 and case in ("original", "return", "through") and i >= 2:
                    end = 2 * (CREDITS[i] + 3) + 3 + len(payers) + len(jobs)
                    assert prefixes.setdefault((reverse, u), books[u][:end]) == books[u][:end]
        results[design] = (" ".join(code), unused)
        use_by_design[design] = use
    return results, use_by_design


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    results, uses = check(gzip.decompress(runs["ARCHIVE"].read_bytes()))
    print(len(results), Counter(code for code, _ in results.values()))
    for (name, skip, reverse), result in results.items():
        if skip == 7134 and not reverse:
            print(name, result)
