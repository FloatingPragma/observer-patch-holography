"""Reconstruct the optical catches, follow the probe on local clocks, and price the return."""

from collections import Counter, deque
from copy import deepcopy
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE.parent / "read.py"))
load = PREVIOUS["load"]
peers = PREVIOUS["peers"]
inbound = PREVIOUS["inbound"]
decode_prefix = PREVIOUS["BASE"]["decode_prefix"]
X, R, L, P = 32676889, 32676866, 32676876, 32676871
D, N = 32676894, 32676893
NAMED = {"X": X, "R": R, "L": L, "P": P, "D": D, "N": N}


def catch_books(sense, case, catch, optical, catches):
    """Rebuild all six opening books from the independently archived flight."""
    old = catches[f"{sense}/{case}/{catch}"]
    trial = optical[f"{sense}/{case}"]
    key = "final" if case == "blank" else "at_D"
    raw = bytes.fromhex(trial["prefixes"][key])
    if old["pay"]:
        u, v, out, got = old["pay"]
        assert (u, v) == (D, catch)
        raw += bytes([out, got])
    route = decode_prefix(raw.hex(), old["source"])
    books = {u: bytearray() for u in NAMED.values()}
    for i, (u, v) in enumerate(zip(route, route[1:])):
        if u in books:
            books[u].append(raw[2 * i])
        if v in books:
            books[v].append(raw[2 * i + 1])
    counts = [len(raw) // 2] * 2
    assert old["counts"] == [counts, counts]
    return (
        {name: books[u].hex() for name, u in NAMED.items()},
        counts,
        Counter(route[1:]),
    )


def observe(payer, receiver, credits):
    """Append the issue and receipt. Only the receiver advances its credit."""
    before = credits[payer]
    credits[receiver] += 1
    return [
        payer,
        receiver,
        peers(payer).index(receiver),
        3 + inbound(receiver).index(payer),
        before,
        credits[receiver],
    ]


def verify(rows):
    optical = load(HERE.parent / "paired_star.json.gz")["trials"]
    catches = load(HERE.parent / "opened_x.json.gz")["flights"]
    seen = set()
    for sense, case, catch in product((-1, 1), ("flight", "last", "blank"), ("X", "N")):
        past, counts, cut = catch_books(sense, case, NAMED[catch], optical, catches)
        occupied = case != "blank" and catch == "X"
        assert cut[X] == int(occupied)
        for exit_name, fund in product(("R", "L"), ("probe", "off")):
            key = f"{sense}/{case}/{catch}/{exit_name}/{fund}"
            row = rows[key]
            seen.add(key)
            assert row["past"] == past and row["counts"] == counts
            exit_site = NAMED[exit_name]
            observed = []
            bids = []
            credits = cut.copy()
            expected_work = {
                "X": [1 if occupied else 2, exit_site],
                "R": [1, X],
                "after": None,
            }
            if fund == "probe":
                observed.append(observe(R, X, credits))
                if occupied:
                    observed.append(observe(X, exit_site, credits))
                # Both bids use a copy of the same cut. P receives on this
                # visit only if R has enough for its next ordinary issue.
                price = int(not (occupied and exit_site == R))
                expected_work["after"] = [price, P]
                for bid in range(2):
                    bids.append(observe(R, P, credits.copy()) if bid >= price else None)
                if occupied:
                    following = P if exit_site == R else 32670739
                    observed.append(observe(exit_site, following, credits))
            assert row["steps"] == observed, key
            assert row["work"] == expected_work, key
            assert row["bids"] == bids, key
    assert rows.keys() == seen
    return len(seen)


def remainder_path(start, book):
    """One free surplus starts at start. Consume both copies of every transfer."""
    words = {int(k): deque(bytes.fromhex(w)) for k, w in book.items()}
    edges = []
    payer = start
    while words.get(payer):
        door = words[payer].popleft()
        assert door in range(3)
        receiver = peers(payer)[door]
        priority = inbound(receiver)
        if receiver == 32676880:  # Existing V-first receiving instrument
            priority = priority[::-1]
        assert words[receiver].popleft() == 3 + priority.index(payer)
        edges.append((payer, receiver))
        payer = receiver
    assert not any(words.values()), "Disconnected or unpaired receipts"
    return edges


def checked_endpoint(initial, grants, edges):
    """Compare holdings and next doors from a common initial apparatus."""
    delta = Counter(initial)
    delta.update(grants)
    first = {}
    after = {}
    for u, v in edges:
        door = peers(u).index(v)
        assert after.get(u, door) == door
        first.setdefault(u, door)
        after[u] = (door + 1) % 3
        delta[u] -= 1
        delta[v] += 1
    holdings = {u: n for u, n in delta.items() if n}
    directions = {u: n for u, j in first.items() if (n := (after[u] - j) % 3)}
    return holdings, directions, first


def verify_balances(balances, shots):
    assert balances.keys() == {"-1", "1"}
    bills = []
    for sense, arms in balances.items():
        assert arms.keys() == {"flight", "blank"}
        endpoints = {}
        opening_directions = {}
        for name, row in arms.items():
            reference = shots[f"{sense}/{name}/X/R/probe"]
            assert row["start"] == 0
            assert row["received"] == reference["steps"][0]
            assert row["returned"] == (
                reference["steps"][1] if name == "flight" else None
            )
            assert row["bids"] == reference["bids"]
            price = next(
                i for i, ticket in enumerate(row["bids"]) if ticket is not None
            )
            assert row["job"] == row["bids"][price]
            before = [(R, X)] + ([(X, R)] if name == "flight" else []) + [(R, P)]
            # P began vacant on this mounting and holds its first receipt.
            assert row["cleared"] == {}
            assert set(map(int, row["options"])) == {X, R}
            for destination, book in row["options"].items():
                u = int(destination)
                edges = before + remainder_path(u, book)
                inventory, dirs, initial = checked_endpoint(
                    [X] if name == "flight" else [], [R] * (1 + price) + [u], edges
                )
                for payer, door in initial.items():
                    assert opening_directions.setdefault(payer, door) == door
                endpoints[name, u] = inventory, dirs
            bills.append((name, 2 + price))
        target = endpoints["flight", R]
        # The third grant-equivalent unit pays observer 32670725 in both arms.
        # R completes a turn and X advances one door.
        assert target == ({X: 1, P: 1, 32670725: 1}, {X: 1})
        assert {k for k, v in endpoints.items() if v == target} == {
            ("blank", X),
            ("flight", R),
        }
    assert sorted(bills) == [("blank", 3)] * 2 + [("flight", 2)] * 2


def reject_altered_shots(shots):
    key = "1/flight/X/R/probe"
    for field, row_index, column in (
        ("steps", 1, 5),
        ("bids", 0, 2),
        ("work", "after", 0),
    ):
        bad = deepcopy(shots)
        bad[key][field][row_index][column] += 1
        try:
            verify(bad)
        except AssertionError:
            continue
        raise AssertionError(f"Accepted changed {field} for {key}")


def check_source_witness(rows):
    """Match the original optical tickets and work standards on both witness mountings."""
    detector = run_path(str(HERE.parent / "witness_charge/read.py"))
    register = load(HERE.parent / "b_probe.json.gz")
    original = load(HERE.parent / "paired_star.json.gz")["trials"]
    catches = load(HERE.parent / "opened_x.json.gz")["flights"]
    for key, measurement in register["optical"].items():
        sense, source, dst = key.split("/")
        capture, case = ("N", "flight") if source == "divert" else ("X", source)
        direction = "R" if int(dst) == R else "L"
        shot = rows[f"{sense}/{case}/{capture}/{direction}/probe"]
        record = catches[f"{sense}/{case}/{NAMED[capture]}"]
        last = record["pay"]
        prefix = original[f"{sense}/{case}"]["prefixes"]["at_D" if last else "final"]
        raw = bytes.fromhex(prefix) + (bytes(last[2:]) if last else b"")
        assert sha256(raw).hexdigest() == measurement["prefixSHA256"]
        for u in ("X", "R", "D", "N"):
            assert shot["past"][u] == measurement["past"][str(NAMED[u])]
        for u in ("X", "R"):
            free, price, (out, _) = measurement["prices"][str(NAMED[u])]
            assert not free and shot["work"][u] == [price, peers(NAMED[u])[out]]
        ref = register["references"][measurement["reference"]]["tests"]["empty"]
        answers = detector["read"](measurement["tests"], ref, register)
        expected = {
            "flight": (21, Fraction(55, 3)),
            "last": (21, Fraction(55, 3)),
            "divert": (0, Fraction(8, 3)),
            "blank": (0, 0),
        }
        assert tuple(a[2] for a in answers) == expected[source]
    assert len(register["optical"]) == 16


def physical_budget():
    # If equal work corresponds to equal forward/backward photon energies on
    # a free stationary target, the target mass shell fixes the return energy.
    # Units m=E=1. 'BackwardBudget.lean' allows arbitrary residual causal products.
    rest = incident = Fraction(511)
    exclusive = rest * incident / (rest + 2 * incident)
    inclusive_upper = rest / 2
    assert exclusive == Fraction(511, 3) < inclusive_upper < incident
    # Beam and support's net (energy - c * longitudinal momentum) necessary
    # if a full grant is actually returned as a backwards 511-keV null ray.
    missing = 2 * incident - rest
    assert missing == 511
    return exclusive, inclusive_upper, missing


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    shots = load(HERE / "books.json.gz")
    count = verify(shots)
    verify_balances(load(HERE / "balance.json.gz"), shots)
    check_source_witness(shots)
    reject_altered_shots(shots)
    print(
        f"{count} preparations verified on the opening books, receipts and probe prices."
    )
    print(
        "Conditional elastic energy, inclusive upper limit, minimum additional directed budget (keV):",
        *physical_budget(),
    )
