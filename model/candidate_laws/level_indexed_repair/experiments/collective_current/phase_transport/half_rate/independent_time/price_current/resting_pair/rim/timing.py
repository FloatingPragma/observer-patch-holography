"""Hold the four price predictions fixed, then check the observed clock and route."""

from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREV = run_path(str(HERE.parent / "time_read.py"))
R, MEM, A, Q, U, C = (PREV[k] for k in ("R", "MEM", "A", "Q", "U", "C"))
ROUTE = R["ROUTES"][0]
assert ROUTE == (U, C, 65176, 65165, 65176, C, U)
LIMIT = 42


def predictions():
    """Only the resting probe books are used to select a forecast."""
    records = PREV["retrieve"](PREV["MAIN"])
    (arms,) = [
        entry for rev, flip, i, _, entry in records if not rev and not flip and i == 54
    ]
    bills = []
    for _, _, bids, *_ in arms:
        assert [b for b, _ in bids] == [[1, 1], [1, 2], [2, 1], [2, 2]]
        # Two single issues with their two matching receipts on the stated doors.
        wanted = {"64784": "02", "64881": "05", "65248": "00", "65201": "03"}
        winners = [sum(bid) for bid, words in bids if words == wanted]
        assert len(winners) == 1
        bills.append(winners[0])
    assert bills == [4, 3, 3, 2]
    return tuple((17, 15, 16)[bills[0] - b] for b in bills)


def price_route(cal, chart, panel, prefix, others):
    """Estimate the return from signed paths with no access to U after departure."""
    assert U not in others
    led = A["ledger"](chart, others, panel - {U}, LIMIT)
    head = A["ledger"](chart, {U: prefix}, {U})
    for dest, source in zip(led, head, strict=True):
        assert dest.keys().isdisjoint(source)
        dest.update(source)
    sent, got, n, issued = led
    graph = R["links"](cal, sent, got, n)
    j = 11
    skipped = 0
    terms = ()
    waits = True
    for x, y in pairwise(ROUTE):
        k = next((t for t in range(j, LIMIT + 1) if (x, t, y) in issued), None)
        if k is None:
            return None
        if x == U:
            if k > 13:
                return None
            start = k
        elif k > j:
            waits &= R["duration"](cal, graph, x, j, k)
            skipped += k - j
        terms += (("f", x, y), ("h", x, n[x, k]))
        key = issued[x, k, y]
        if y != U:
            j, mark = got[key]
            assert mark == sent[key][1]
    assert key not in got and key[:2] == (C, U)
    travel = R["compare"](cal, terms, cal[2] * 3)
    return key, sent[key], start + 3 + skipped, travel and waits


def observe(cal, chart, at, panel, books):
    try:
        prefix = MEM["through"](books[U], 11, chart, C)
        route = price_route(
            cal, chart, panel, prefix, {w: books[w] for w in panel - {U}}
        )
    except (AssertionError, KeyError):
        route = None
    # Only now reveal U's later receipts. Retain a clock outcome on a route miss.
    try:
        sent, got, n, _ = A["ledger"](chart, books, panel, LIMIT)
        edges = A["matched"](sent, got)
        R["witness"](edges)
        limit = {k: (i, j) for k, (i, j) in edges.items() if k[0] != U or i <= 21}
        paths = Q["returns"](at, limit, n)
        count = sum(R["compare"](cal, z, cal[2]) for z in paths[:21])
    except (AssertionError, KeyError):
        return 0, None, False
    if route is None:
        return count, None, False
    key, ticket, estimate, passed = route
    if key not in got:
        return count, None, False
    actual, mark = got[key]
    valid = (
        passed
        and sent[key] == ticket
        and mark == ticket[1]
        and actual == estimate <= 22
    )
    return count, actual, valid


def trail(chart, books):
    """Retrospective route comparison. Omit U's final intake and all later ordinals."""
    _, got, n, issued = A["ledger"](chart, books, set(ROUTE), LIMIT)
    j = 11
    contacts = []
    for x, y in pairwise(ROUTE):
        k = next((t for t in range(j, LIMIT + 1) if (x, t, y) in issued), None)
        if k is None:
            return None
        key = issued[x, k, y]
        contacts.append((j, k, key[2], n[x, k]))
        if y != U:
            j = got[key][0]
    return tuple(contacts)


def audit(changes=None):
    before = predictions()
    chart, at, panel, examples = MEM["setup"](0)
    cal = R["train"](chart, at, panel, examples)
    result = {}
    source = run_path(str(HERE / "read.py"))
    if changes is not None:
        original = [trail(chart, t) for t in source["controls"]()]
    for rim, arm, books in source["trials"]():
        assert (rim, arm) not in result and arm in range(4)
        count, actual, valid = observe(cal, chart, at, panel, books)
        result[rim, arm] = count, before[arm], actual, valid
        if changes is not None and valid:
            path = trail(chart, books)
            assert path is not None
            changes[rim, arm] = path != original[arm]
    assert len(result) == 120 and len({rim for rim, arm in result}) == 30
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    changed = {}
    rows = audit(changed)
    print(Counter(rows.values()))
    for key, (count, predicted, actual, valid) in rows.items():
        if count != 21 or predicted != actual or not valid:
            print("Miss", key, count, predicted, actual, valid)

    print(
        "Different route through issue, correct date",
        Counter(
            (change, rows[key][1] == rows[key][2]) for key, change in changed.items()
        ),
    )
