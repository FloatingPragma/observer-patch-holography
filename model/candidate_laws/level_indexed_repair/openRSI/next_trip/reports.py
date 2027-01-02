"""Opening 1522. Choose which first payer to ask for after seeing the interior."""

from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path

FLIGHT = (
    Path(__file__).resolve().parents[2]
    / "experiments/cut_variance/nested_sources/annular_balance/regional_algebra"
    / "stock/reference/sector/free_arrival/overlap/environment/flight"
)
F = run_path(str(FLIGHT / "read.py"))
R, load = F["R"], F["load"]


def catalogue():
    geo = load(R["CUT"] / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in geo["sites"].items()}
    sink = geo["sink"]
    regions = run_path(str(R["CUT"] / "shared/measure.py"))["rims"]
    inside = list(regions(sites, sink))[8][0]
    assert len(inside) == 145
    starts = load(R["FRESH"] / "books.json.gz")["1522"]["arms"]
    books = load(FLIGHT.parent / "all.json.gz")["1522"]
    trips = load(FLIGHT / "trips.json.gz")
    assert set(books) == set(trips) == set(R["KEYS"])
    classes = defaultdict(list)
    previous, answers = {}, {}
    seen = set()
    for k, rows in books.items():
        initial = starts[k]["source"]
        balances = tuple(
            sum(1 if w & 7 < 3 else -1 for w in bytes.fromhex(initial.get(str(h), "")))
            for h in (0, 3, 9, 4, 6)
        )
        assert {0, 3, 9, 4, 6} <= set(inside)
        seen.add(balances)
        assert len(rows) == 40 and set(rows) == set(trips[k])
        for m, words in rows.items():
            v = k, int(m)
            cells = tuple(
                sorted((int(h), w) for h, w in words.items() if int(h) in inside)
            )
            classes[balances, cells].append(v)
            previous[v] = words
            answers[v] = F["read_trip"](sites, sink, 226, trips[k][m]["226"])
    assert len(seen) == len(books) == 16 and len(answers) == 640
    return sites, classes, previous, answers


def first(sites, book, h):
    word = bytes.fromhex(book.get(str(h), ""))
    return next(iter(F["payers"](sites, h, word)), None)


def transcript(menu, ask, mode):
    # menu is the set of arms compatible with the interior and public catalogue.
    # The actual external setting is withheld from this rule.
    if not menu:
        return ()
    if menu == (45, 91, 159):
        return (ask(45) == 26,)
    if menu == (51, 103, 105, 113, 187):
        return (ask(191) == 226,)
    if menu == (51, 103, 105, 113, 195):
        return (ask(195) == 240,)
    if menu == (103, 185, 187):
        a = ask(191)
        if mode == "payer":
            return (a,)
        return (False,) if a is None else (True, a == 236)
    assert menu == (51, 103, 105, 185, 187, 195)
    a = ask(191)
    if mode == "payer":
        return (a,) if a is not None else (None, ask(195))
    if mode == "short":
        if a == 226:
            return (True,)
        if a == 148:
            return (False, True)
        return (False, False, ask(195) == 240)
    assert mode == "two"
    return (False, ask(195) == 240) if a is None else (True, a == 226)


def hit(menu, ask):
    # Each rule below uses only one local payer. No absence triggers a reply.
    if not menu:
        return ()
    if menu in ((45, 91, 159), (103, 185, 187), (51, 103, 105, 113, 187)):
        h = {45: 45, 103: 140, 51: 187}[menu[0]]
        a = ask(h)
        assert a is not None
        return ((h, a),)
    if menu == (51, 103, 105, 113, 195):
        return tuple((h, True) for h in (107, 195) if ask(h) is not None)
    assert menu == (51, 103, 105, 185, 187, 195)
    return tuple(
        (h, a)
        for h, a in ((191, 226), (191, 148), (195, 240), (285, 232))
        if ask(h) == a
    )


def check():
    sites, classes, previous, answers = catalogue()
    assert len(classes) == 590
    counts = Counter()
    lengths = defaultdict(Counter)
    for group in classes.values():
        outcomes = set(answers[v] for v in group)
        active = len(outcomes) > 1
        menu = tuple(sorted(v[1] for v in group)) if active else ()
        if active:
            counts[len(group), len(outcomes)] += 1
        if len(outcomes) == 4:
            assert sorted(Counter(answers[v] for v in group).values()) == [1, 1, 1, 3]
            # Any one complete local book leaves a pair of different answers.
            # Since the first preparation is fixed inside the class, only the
            # completed second adjustment can vary at an additional observer.
            for h in sites:
                assert any(
                    answers[v] != answers[w]
                    and previous[v].get(str(h), "") == previous[w].get(str(h), "")
                    for v, w in combinations(group, 2)
                )
        for mode in ("payer", "short", "two", "hit"):
            by_report, by_answer = {}, {}
            for v in group:

                def ask(h, book=previous[v]):
                    return first(sites, book, h)

                if mode == "hit":
                    msg = hit(menu, ask)
                    assert len(msg) == int(active)
                else:
                    msg = transcript(menu, ask, mode)
                lengths[mode][len(msg)] += 1
                if mode in ("two", "short"):
                    assert all(type(x) is bool for x in msg)
                assert by_report.setdefault(msg, answers[v]) == answers[v]
                assert by_answer.setdefault(answers[v], msg) == msg
            assert len(by_report) == len(by_answer) == len(outcomes)
            for a, b in combinations(by_report, 2):
                assert a != b[: len(a)] and b != a[: len(b)]
    assert counts == {(3, 2): 2, (5, 2): 4, (3, 3): 2, (6, 4): 2}
    assert len(classes) + sum((m - 1) * n for (_, m), n in counts.items()) == 606
    assert lengths["payer"] == {0: 596, 1: 40, 2: 4}
    assert lengths["two"] == {0: 596, 1: 28, 2: 16}
    assert lengths["short"] == {0: 596, 1: 34, 2: 6, 3: 4}
    costs = {mode: sum(i * n for i, n in v.items()) for mode, v in lengths.items()}
    assert costs == {"payer": 48, "short": 58, "two": 60, "hit": 44}
    return costs


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Replies across the 640 preparations", check())
