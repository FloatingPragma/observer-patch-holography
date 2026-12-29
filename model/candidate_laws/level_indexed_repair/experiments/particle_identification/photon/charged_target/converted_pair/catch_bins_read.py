"""Read the three-bin X detector from bilateral tickets, work prices and receipt clocks."""

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPEN = run_path(str(HERE / "opened_x_read.py"))
load, peers, priced, ticket = (OPEN[k] for k in ("load", "peers", "PRICED", "ticket"))
X, D, N, B = (OPEN[k] for k in ("X", "D", "N", "B"))
BINS = peers(X)
DONORS = (32670739, B, 32676871)
PATTERNS = tuple(v for v in product(range(4), repeat=3) if sum(v) == 3)
CODE = run_path(str(HERE.parent / "recoil_spectrum/read.py"))


def decode(row, grants, permissions):
    """Each grant goes to a named driver. All other stations may only receive."""
    assert set(row) == {"before", "after", "tickets", "origin", "close"}
    assert set(grants) == set(permissions) and set(grants).isdisjoint(BINS)
    sites = (*BINS, *grants)
    opening, closing = (priced(row[key], sites) for key in ("before", "after"))
    stock = {u: n + grants.get(u, 0) for u, (n, _) in opening.items()}
    door = {u: k for u, (_, k) in opening.items()}
    # A cycle can pay non-bin recipients too. Their actual receipt slot
    # identifies the sender and all nine standard payments are checked.
    records = iter(row["tickets"])
    receipts = Counter()
    for u, allowed in permissions.items():
        for _ in range(allowed):
            if stock[u] < 2:
                break
            v = peers(u)[door[u]]
            assert next(records) == ticket(u, v)
            stock[u] -= 1
            door[u] = (door[u] + 1) % 3
            if v in stock:
                stock[v] += 1
            receipts[u, v] += 1
    assert next(records, None) is None
    assert closing == {u: (stock[u], door[u]) for u in sites}
    counts = tuple(sum(receipts[u, v] for u in grants) for v in BINS)
    effects = tuple(closing[v][0] - opening[v][0] for v in BINS)
    dates = tuple(
        last - first for first, last in zip(row["origin"], row["close"], strict=True)
    )
    assert len(dates) == 3 and counts == effects == dates
    return counts, receipts, opening


def verify(data):
    assert set(data) == {"tests", "controls"}
    assert BINS == (32676876, D, 32676866)
    assert all(
        set(peers(u)) & set(BINS) == {v} for u, v in zip(DONORS, BINS, strict=True)
    )
    past = load(HERE / "paired_star.json.gz")["trials"]
    origins = {}
    for turn, case, dest in product((-1, 1), ("flight", "last"), (X, N)):
        trial = past[f"{turn}/{case}"]
        prefix = CODE["decode_prefix"](trial["prefixes"]["at_D"], trial["start"])
        assert prefix[-2:] == [B, D]
        intake = Counter(prefix[1:] + [dest])
        origins[turn, case, dest] = [intake[v] for v in BINS]
    assert set(tuple(v) for v in origins.values()) == {(0, 1, 0)}

    controls = {}
    for pattern in PATTERNS:
        k = "".join(map(str, pattern))
        row = data["controls"][k]
        funds = {u: 3 * n for u, n in zip(DONORS, pattern, strict=True)}
        answer, receipts, before = decode(row, funds, funds)
        assert all(n == 1 for n, _ in before.values())
        for u, n in zip(DONORS, pattern, strict=True):
            assert all(receipts[u, v] == n for v in peers(u))
        assert row["origin"] == origins[1, "flight", X]
        assert len(row["tickets"]) == 9 and answer == pattern
        controls[k] = answer
    assert set(controls) == set(data["controls"]) and len(set(controls.values())) == 10

    tests = {}
    for turn, case, dest, side, dose in product(
        (-1, 1), ("flight", "last"), (X, N), range(3), (1, 2, 3)
    ):
        k = f"{turn}/{case}/{dest}/{side}/{dose}"
        row = data["tests"][k]
        counts, receipts, before = decode(row, {X: dose}, {X: dose})
        caught = int(dest == X)
        assert before[X] == (caught, side) and all(before[v][0] == 1 for v in BINS)
        assert row["origin"] == origins[turn, case, dest]
        expected = [BINS[(side + n) % 3] for n in range(dose - 1 + caught)]
        assert row["tickets"] == [ticket(X, v) for v in expected]
        assert counts == tuple(expected.count(v) for v in BINS)
        assert sum(counts) == dose - 1 + caught
        # The local observations do not depend on which funded source or
        # launch sense supplied the incident unit, at a fixed destination.
        assert row == data["tests"][f"1/flight/{dest}/{side}/{dose}"]
        tests[k] = counts
    assert set(tests) == set(data["tests"]) and len(tests) == 72
    # Equal enrollment over the three starting doors. With the dose and
    # capture choice known, count-only decoding has one best guess per
    # distinct observed vector. Ticket ordering contains more information.
    choices = {
        (dest, dose): len(
            {tests[f"1/flight/{dest}/{side}/{dose}"] for side in range(3)}
        )
        for dest, dose in product((X, N), (1, 2, 3))
    }
    assert choices == {(X, 1): 3, (X, 2): 3, (X, 3): 1, (N, 1): 1, (N, 2): 3, (N, 3): 3}
    assert Fraction(sum(choices.values()), 18) == Fraction(7, 9)
    return controls, tests


def observations():
    """Return the ten independently read triples in lexicographic input order."""
    controls, _ = verify(load(HERE / "catch_bins.json.gz"))
    return tuple(controls[k] for k in sorted(controls))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    observed = observations()
    print(
        "All 72 catch questions agree on prices, bilateral tickets and local clock changes. All ten equal-total source controls resolve their three-bin counts."
    )
    print(
        "For a caught unit, one, two and three extra grants pay one, two and three rotating bins; after diversion they pay zero, one and two. Three caught payouts give (1,1,1) on every starting door."
    )
