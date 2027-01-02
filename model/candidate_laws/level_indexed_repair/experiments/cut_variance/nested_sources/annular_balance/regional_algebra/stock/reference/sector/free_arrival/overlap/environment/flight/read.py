"""An unmarked release after both adjustments on bounded opening 1522."""

from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "read.py"))
R = P["R"]
load = R["load"]
MAIN = tuple(product(("2/0", "3/0"), (185, 187)))
CONTROL = tuple(product(("2/0", "3/0"), (105, 113)))


def payers(sites, h, word):
    return tuple(sites[h]["priority"][(w & 7) - 3] for w in word if w & 7 >= 3)


def read_trip(sites, sink, u, book):
    path = R["R"]["trace"](book, u, sites, sink)
    caller = payers(sites, u, bytes.fromhex(book.get(str(u), "")))
    listener = payers(sites, 389, bytes.fromhex(book.get("389", "")))
    assert caller == tuple(a for a, b, _ in path if b == u)
    assert listener == tuple(a for a, b, _ in path if b == 389)
    # The path is recovered from the paired records of one surplus.
    # Neither elapsed time nor a comparison of remote clocks enters.
    count, heard, back = 0, False, None
    for _, target, _ in path:
        if target == 389:
            heard = True
        if target == u:
            count += 1
            if heard and back is None:
                back = count
    return caller, listener, back


def minimum(sites, classes, previous, outcomes):
    pairs = [
        (a, b)
        for group in classes.values()
        for a, b in combinations(group, 2)
        if outcomes[a] != outcomes[b]
    ]
    assert len(classes) == 590 and len(pairs) == 50
    assert sum(len(set(outcomes[v] for v in vs)) > 1 for vs in classes.values()) >= 10

    # At fixed interior the measured net grants specify the source.
    # The first-stage book at each additional home is then the same.
    # Test the entire signed second-stage book, even with blanks.
    def mask(h):
        return sum(
            1 << i
            for i, (a, b) in enumerate(pairs)
            if previous[a].get(str(h)) != previous[b].get(str(h))
        )

    by_home = {h: mask(h) for h in sites}
    masks = set(by_home.values()) - {0}
    assert len(masks) == 24
    goal = (1 << len(pairs)) - 1
    assert all((x | y) != goal for x, y in product(masks, repeat=2))
    assert by_home[45] | by_home[191] | by_home[195] == goal
    assert (by_home[226] | by_home[389]).bit_count() == 38
    assert all((by_home[226] | by_home[389] | x) != goal for x in masks)
    lookup = {}
    for interior, vs in classes.items():
        for v in vs:
            key = interior, tuple(previous[v].get(str(h)) for h in (45, 191, 195))
            assert lookup.setdefault(key, outcomes[v]) == outcomes[v]
    assert len(lookup) == 614
    assert sum(len(group) * (len(group) - 1) // 2 for group in classes.values()) == 100
    demo = (("0/0", 185), ("0/0", 187))
    assert any(set(demo) <= set(group) for group in classes.values())
    for h in ("226", "389"):
        assert previous[demo[0]].get(h) == previous[demo[1]].get(h)
    assert [outcomes[v][0][1] for v in demo] == [191, 181]
    print(
        len(classes),
        "interior classes,",
        len(pairs),
        "conflicts,",
        len(lookup),
        "refined classes",
    )


def forecast():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    geo = load(R["CUT"] / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in geo["sites"].items()}
    sink = geo["sink"]
    cuts = list(run_path(str(R["CUT"] / "shared/measure.py"))["rims"](sites, sink))
    inside = cuts[8][0]
    starts = {b for _, b in cuts[8][1]}
    assert len(starts) == 40 and len(inside) == 145
    contacts = {
        u: [
            (v, None if v == sink else 3 + sites[v]["priority"].index(u))
            for v in cfg["near"]
        ]
        for u, cfg in sites.items()
    }
    source = load(R["FRESH"] / "books.json.gz")["1522"]["arms"]
    enrolled = load(HERE.parent / "all.json.gz")["1522"]
    assert set(enrolled) == set(R["KEYS"])
    previous, outcomes, control = {}, {}, {}
    classes = defaultdict(list)
    reports = defaultdict(list)
    distinct_grants = set()
    predicted = {}
    for key, table in enrolled.items():
        assert set(map(int, table)) == starts
        initial = source[key]["source"]
        before = P["prepare"](1522, initial)
        # Every setting is identifiable by grant balances in the region.
        balances = tuple(
            sum(1 if w & 7 < 3 else -1 for w in bytes.fromhex(initial.get(str(h), "")))
            for h in (0, 3, 9, 4, 6)
        )
        distinct_grants.add(balances)
        for m, added in table.items():
            v = key, int(m)
            previous[v] = added
            latest = before.copy()
            for h, raw in added.items():
                for w in bytes.fromhex(raw):
                    if w & 7 < 3:
                        latest[int(h)] = w
                    else:
                        latest[int(h)] |= w & 248
            cells = tuple(
                sorted((u, row) for u, row in added.items() if int(u) in inside)
            )
            classes[balances, cells].append(v)
            prefix = tuple(
                payers(
                    sites,
                    h,
                    bytes.fromhex(initial.get(str(h), "") + added.get(str(h), "")),
                )[:1]
                for h in (2, 32, 74, 144)
            )
            reports[prefix].append(v)
            predicted[key, m] = {}
            for u in ("144", "226") if v in MAIN + CONTROL else ("226",):
                raw = P["release"](int(u), latest, contacts, sink)
                book = {str(h): data.hex() for h, data in raw.items()}
                predicted[key, m][u] = book
                out = read_trip(sites, sink, int(u), book)
                (outcomes if u == "226" else control)[v] = out
    assert len(distinct_grants) == 16 and len(outcomes) == 640 and len(control) == 8
    minimum(sites, classes, previous, outcomes)
    for i, v in enumerate(MAIN + CONTROL):
        a = 1 if i % 4 < 2 else 9
        h, k = ((49, 185), (49, 187), (105, 109), (55, 109))[(i % 2) + 2 * (i // 4)]
        assert reports[((a,), (55,), (h,), (k,))] == [v]
    assert (
        len(
            {
                (source[k]["source"].get("226"), previous[k, m].get("226"))
                for k, m in MAIN
            }
        )
        == 1
    )

    def pair(data, v):
        _, contacts, back = data[v]
        return contacts[0], back

    assert [pair(outcomes, v) for v in MAIN] == [(328, 1), (328, 1), (454, 2), (328, 4)]
    assert [pair(control, v) for v in MAIN] == [(328, 1), (328, 1), (454, 1), (454, 2)]
    assert [outcomes[v][0] for v in MAIN] == [
        (277, 191, 181),
        (277,),
        (277, 191, 181, 277),
        (277, 181, 191, 277),
    ]
    for a, b in (CONTROL[:2], CONTROL[2:]):
        assert outcomes[a] == outcomes[b] and outcomes[a][2] is None
    assert [pair(outcomes, v)[0] for v in CONTROL] == [450, 450, 454, 454]
    tally = Counter((a[1:2], b[:1]) for a, b, _ in outcomes.values())
    assert sum(n for (a, _), n in tally.items() if a == (181,)) == 303
    assert sum(n for (_, b), n in tally.items() if b == (328,)) == 217
    assert tally[(181,), (328,)] == 165
    print("Both", tally[(181,), (328,)], "four answers", [outcomes[v] for v in MAIN])

    return predicted


def check():
    predicted = forecast()
    trips = load(HERE / "trips.json.gz")
    assert set(trips) == set(R["KEYS"])
    assert predicted == {
        (k, m): row for k, table in trips.items() for m, row in table.items()
    }
    total = sum(
        (w & 7) < 3
        for t in predicted.values()
        for book in t.values()
        for words in book.values()
        for w in bytes.fromhex(words)
    )
    assert total == 664546
    print("Transfers over 648 releases", total)


if __name__ == "__main__":
    check()
