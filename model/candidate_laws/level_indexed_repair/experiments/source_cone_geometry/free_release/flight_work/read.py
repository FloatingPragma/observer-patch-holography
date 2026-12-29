"""Reconstruct the price of each addressed job and test the partner's return count."""

import gzip
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
PAYER, PARTNER = 3432, 3621


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def prices(trials, ports, home):
    """Minimum tested bid for each named receiver; every purchase has two signed ends."""
    doors = ports[str(home)][0]
    assert len(set(doors)) == 3 and len(trials) == 4
    price = {}
    last = []
    for grant, tickets in enumerate(trials):
        if grant:
            assert tickets[:-1] == last and len(tickets) == len(last) + 1
        last = tickets
        for j, (u, v, sent, received, debit, credit) in enumerate(tickets):
            assert u == home and doors[sent % 8] == v and sent % 8 < 3
            assert 3 <= received % 8 < 6 and ports[str(v)][1][received % 8 - 3] == u
            assert sent >> 3 == received >> 3 and debit > 0 and credit > 0
            if j:
                assert tickets[j-1][4] + 1 == debit
                assert (tickets[j-1][2] % 8 + 1) % 3 == sent % 8
            price.setdefault(v, grant)
    assert set(price) == set(doors)
    return price


def check():
    data = load(HERE / "books.json.gz")
    root = HERE.parents[2] / "particle_identification/propagation/ordinary_front/single_issue"
    old = load(root / "absorbers/recombine/circulation/natural/return_clock/books.json.gz")
    for arm, observation in data["arms"].items():
        src, dst = [], []
        for sample in observation["samples"]:
            src.append(prices(sample[str(PAYER)], data["ports"], PAYER))
            dst.append(prices(sample[str(PARTNER)], data["ports"], PARTNER))
        assert sorted(src[0].values()) == sorted(dst[1].values()) == [0, 1, 2]
        assert sorted(src[1].values()) == sorted(dst[0].values()) == [1, 2, 3]
        assert all(dst[0][v] - dst[1][v] == 1 for v in dst[0])
        forecast = dst[1][PAYER]

        path = observation["interval"]
        prior = old["arms"][arm]["science"]
        start = prior.index(path[0])
        assert prior[start:start+len(path)] == path
        assert prior[start-1][1] == PAYER and prior[start-1][5] == 1381
        assert path[0][:2] == [PAYER, PARTNER] and path[0][4] == 1384
        assert path[-1][:2] == [PARTNER, PAYER] and path[-1][4:] == [1297, 1382]
        assert not any(t[:2] == [PARTNER, PAYER] for t in path[:-1])
        arrivals = [t[5] for t in path if t[1] == PARTNER]
        assert arrivals == list(range(arrivals[0], arrivals[-1] + 1))
        assert forecast == arrivals[-1] - arrivals[0]
        print(f"{arm}: 3621's immediate-return bid is {forecast};"
              f" its freely settling return required {len(arrivals)-1} further receipts.")


def held():
    data = load(HERE / "held.json.gz")
    ports, path = data["ports"], data["path"]
    assert data["seed"] == 1493 and path[-1][1] is None
    selected, enrolled = [], set()
    for i, (u, v, debit_word, credit_word, debit, credit) in enumerate(path):
        assert ports[str(u)][0][debit_word % 8] == v
        assert debit_word % 8 < 3 and debit > 0
        if v is None:
            assert i == len(path) - 1 and credit_word is None and credit is None
            continue
        doors, priority, working = ports[str(v)]
        assert priority[credit_word % 8 - 3] == u and 3 <= credit_word % 8 < 6
        assert debit_word >> 3 == credit_word >> 3 and credit > 0 and path[i+1][0] == v
        if len(selected) < 12 and v not in enrolled and u in doors and all(working):
            selected.append(i)
            enrolled.add(v)
    assert [panel["offset"] for panel in data["panels"]] == selected
    forecasts, completed = [0]*3, [0]*3
    for panel in data["panels"]:
        offset = panel["offset"]
        caller, receiver, *_ = path[offset]
        forecast = prices(panel["bids"], ports, receiver)[caller]
        forecasts[forecast] += 1
        intervening = 0
        for t in path[offset + 1:]:
            if t[:2] == [receiver, caller]:
                assert intervening == forecast
                completed[forecast] += 1
                break
            if t[1] == receiver:
                intervening += 1
        else:
            # If the forecast count of new receipts was reached, the next
            # ordinary issue would have gone through the named outlet.
            assert intervening < forecast
    print("Held seed 1493, by bid 0, 1, 2: enrolled", forecasts, "returned", completed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    held()
