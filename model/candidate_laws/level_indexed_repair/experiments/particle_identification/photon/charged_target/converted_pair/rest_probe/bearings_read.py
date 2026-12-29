"""Predict the withheld work arm and tested prices from four two-observer readings."""

from collections import defaultdict
from copy import deepcopy
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE / "read.py"))
X, R, L, D, P, N, peers, inbound, load = (
    PRIOR[k] for k in ("X", "R", "L", "D", "P", "N", "peers", "inbound", "load")
)
PILOT = {L: 32670739, D: 32676891, P: 32676864}
SOURCE = {L: X, D: X, P: R}
DOSES = (1, 1, 1, 1, 0, 2, 0, 1, 2, 2, 1, 0, 1, 1, 0, 2, 1)
CASES = {
    "optical": ("flight", X),
    "short": ("last", X),
    "dark": ("blank", X),
    "divert": ("flight", N),
}


def counter_slots(receiver, words):
    """Receiver hears only the signal and its pilot. Each pilot closes one slot."""
    count = 0
    readings = []
    mark = 3 + inbound(receiver).index(PILOT[receiver])
    signal = 3 + inbound(receiver).index(SOURCE[receiver])
    for byte in bytes.fromhex(words[str(receiver)]):
        if byte == mark:
            readings.append(count)
            count = 0
        else:
            assert byte == signal
            count += 1
    assert count == 0 and len(readings) == len(DOSES)
    return tuple(readings)


def key_from_sides(words):
    return tuple(counter_slots(u, words)[:4] for u in (L, D))


def predict(state, doses):
    """Only R and X may reissue. Record every paid contact in its detector slot."""
    nx, hx, nr, hr = state
    trials = []
    for dose in doses:
        assert type(dose) is int and dose >= 0
        nr += dose
        contacts = []
        while nr > 1 or nx > 1:
            if nr > 1:
                v = peers(R)[hr]
                hr = (hr + 1) % 3
                nr -= 1
                nx += int(v == X)
                contacts.append((R, v))
            if nx > 1:
                v = peers(X)[hx]
                hx = (hx + 1) % 3
                nx -= 1
                nr += int(v == R)
                contacts.append((X, v))
        trials.append(contacts)
    return trials, (nx, hx, nr, hr)


def reconstruct(words, trials):
    # Each pilot completes one full turn per slot. Its first door may reflect
    # earlier activity, but one and only one side reaches the paired counter.
    want = defaultdict(bytearray)
    enrolled = {R, X, *PILOT, *PILOT.values()}
    assert set(map(int, words)) == enrolled
    first = {u: bytes.fromhex(words[str(u)])[0] for u in PILOT.values()}
    assert all(v in range(3) for v in first.values())
    for slot in trials:
        for payer, receiver in slot:
            want[payer].append(peers(payer).index(receiver))
            if receiver in enrolled:
                want[receiver].append(3 + inbound(receiver).index(payer))
        for u, pilot in PILOT.items():
            for offset in range(3):
                j = (first[pilot] + offset) % 3
                want[pilot].append(j)
                v = peers(pilot)[j]
                if v in enrolled:
                    assert v == u
                    want[v].append(3 + inbound(v).index(pilot))
    assert words == {str(u): want[u].hex() for u in enrolled}


def final_prices(state):
    nx, hx, nr, hr = state
    return {str(X): [2 - nx, peers(X)[hx]], str(R): [2 - nr, peers(R)[hr]]}


def training(rows):
    registered = {}
    for case, occupied in (("dark", 0), ("short", 1)):
        for h in range(3):
            seen = key_from_sides(rows[f"1/{case}/{h}"]["words"])
            assert seen not in registered
            registered[seen] = (occupied, h)
    assert len(registered) == 6
    # Three slots still leave all three vacant starting directions tied.
    groups = defaultdict(set)
    for (left, right), candidate in registered.items():
        groups[(left[:3], right[:3])].add(candidate)
    assert groups[((0, 0, 0), (0, 0, 0))] == {(0, h) for h in range(3)}
    return registered


def indistinguishable(rows):
    """Both active registrations converge after one return to an omitted passive side."""
    for h in (0, 1):
        missing = peers(X)[h]
        kept = {P, L, D} - {missing}
        # On the *same* first external grant the empty catch fills. The full
        # one pays just the omitted counter and advances to its successor.
        a, s = predict((1, h, 1, 0), [1])
        b, t = predict((0, (h + 1) % 3, 1, 0), [1])
        assert s == t and a[0] == b[0] + [(X, missing)] and b[0] == [(R, X)]
        assert all(v not in kept for _, v in a[0] + b[0])
        # All later contacts under equal doses follow from the four equal
        # working coordinates. Passive counter holdings cannot affect them.
        for sense in (-1, 1):
            x = rows[f"{sense}/optical/{h}"]
            y = rows[f"{sense}/divert/{(h + 1) % 3}"]
            for u in kept:
                assert x["startCredits"][str(u)] == y["startCredits"][str(u)]
                assert x["words"][str(u)] == y["words"][str(u)]
            assert counter_slots(missing, x["words"])[0] == 1
            assert counter_slots(missing, y["words"])[0] == 0


def verify(rows):
    registered = training(rows)
    optical = load(HERE.parent / "paired_star.json.gz")["trials"]
    catches = load(HERE.parent / "opened_x.json.gz")["flights"]
    expected = set()
    for sense, source in product((-1, 1), CASES):
        case, catch = CASES[source]
        _, _, credits = PRIOR["catch_books"](sense, case, catch, optical, catches)
        for h in range(3):
            key = f"{sense}/{source}/{h}"
            expected.add(key)
            row = rows[key]
            words = row["words"]
            observed = key_from_sides(words)
            occupied, direction = registered[observed]
            # The donor, old target hand, P's receipts, receiver clocks and
            # independent price panels never enter the inference above.
            assert (occupied, direction) == (int(case != "blank" and catch == X), h)
            state = (occupied, direction, 1, peers(R).index(X))
            trials, end = predict(state, DOSES)
            for site in (L, D, P):
                forecast = tuple(sum(v == site for _, v in trial) for trial in trials)
                assert counter_slots(site, words) == forecast
            assert row["final"] == final_prices(end)
            assert row["startCredits"] == {str(u): credits[u] for u in PILOT}
            reconstruct(words, trials)
    # Read direction per incident receipt before pooling. Each of two triples
    # contains one whole return. All three pointings are enrolled separately.
    for sense, source, direction in product((-1, 1), ("optical", "short"), range(3)):
        words = rows[f"{sense}/{source}/{direction}"]["words"]
        xbook = bytes.fromhex(words[str(X)])
        incoming = 3 + inbound(X).index(R)
        assert len(xbook) == 14 and xbook[::2] == bytes([incoming]) * 7
        returns = [int(peers(X)[door] == R) for door in xbook[1::2]]
        assert sum(returns[:3]) == sum(returns[3:6]) == 1
        assert returns[:3] == returns[3:6]
        rbook = bytes.fromhex(words[str(R)])
        assert rbook.count(3 + inbound(R).index(X)) == sum(returns)
    assert rows.keys() == expected
    indistinguishable(rows)


def tamper_checks(rows):
    case = "1/optical/0"
    for station in (L, P, R, PILOT[D]):
        altered = deepcopy(rows)
        words = altered[case]["words"]
        words[str(station)] = words[str(station)][2:]
        try:
            verify(altered)
        except (KeyError, AssertionError):
            continue
        raise AssertionError(f"Accepted a deleted event at {station}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = load(HERE / "bearings.json.gz")
    verify(data)
    tamper_checks(data)
    print(
        "24 preparations reconstructed, all three observer clocks, four-slot classification, held work and prices."
    )
