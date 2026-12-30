"""Exact mean of the cumulative local science counter on the two mounted clocks."""

import gzip
import json
from itertools import accumulate, product
from pathlib import Path

HERE = Path(__file__).resolve().parent
T, B, P, Y, R, N = 33363973, 33363974, 33363969, 33360896, 32674305, 33358336
O, K = 32676864, 32676871
WORKERS = {"line": (T, B, P, Y, R), "branch": (T, B, P, Y, R, N)}
PERIOD = {"line": 144, "branch": 368}


def read_books(name):
    with gzip.open(HERE / (name + ".json.gz")) as stream:
        return json.load(stream)


def single(hand, site, edges):
    """Follow one excess unit through a bank with one resident at every worker."""
    hand = list(hand)
    while site >= 0:
        current = site
        site = edges[current][hand[current]]
        hand[current] = (hand[current] + 1) % 3
    return tuple(hand), int(site == -2)


def certify(mode, row):
    workers = WORKERS[mode]
    period = PERIOD[mode]
    peers = {u: row["graph"][str(u)][0] for u in workers}

    def index(v):
        if v in workers:
            return workers.index(v)
        return -2 if v == O else -1

    edges = [[index(v) for v in peers[u]] for u in workers]
    assert all(len(set(peers[u])) == 3 for u in workers)
    assert set(row["graph"][str(K)][0]).isdisjoint(workers)
    assert set(row["graph"][str(O)][0]).intersection(workers) == {R}
    # A path to some terminal from every worker precludes infinite legal firing.
    reachable = set()
    for _ in workers:
        reachable.update(i for i, doors in enumerate(edges)
                         if any(d < 0 or d in reachable for d in doors))
    assert len(reachable) == len(workers)
    openings = tuple(product(range(3), repeat=len(workers)))
    drops = [{h: single(h, i, edges) for h in openings} for i in range(len(workers))]
    clock = drops[workers.index(T)]
    image = set(openings)
    depth = 0
    while True:
        successor = {clock[h][0] for h in image}
        if successor == image:
            break
        image = successor
        depth += 1
    start = min(image)
    cycle = [start]
    h = clock[start][0]
    while h != start:
        cycle.append(h)
        h = clock[h][0]
    assert set(cycle) == image and len(cycle) == period and depth == 21

    # Discover integer outlet gains by counting actual exits of the single-chip
    # model around the entire orbit. Verify the Dirichlet problem independently.
    gains = {u: sum(drop[h][1] for h in cycle)
             for u, drop in zip(workers, drops, strict=True)}
    values = {**gains, O: period}
    for u in workers:
        assert 3 * gains[u] == sum(values.get(v, 0) for v in peers[u])
    # Integer hand potential, in units of 1/period. The three increments sum to 0.
    phi = {hand: sum(gains[u] - values.get(v, 0)
                     for u, k in zip(workers, hand, strict=True) for v in peers[u][:k])
           for hand in openings}
    for u, drop in zip(workers, drops, strict=True):
        # Every single-source addition induces a permutation on the sole orbit.
        assert {drop[h][0] for h in image} == image
        for h in openings:
            a, paid = drop[h]
            b, tick = clock[h]
            assert period * paid == gains[u] + phi[h] - phi[a]
            # Actual stabilization and its cumulative O count commute with T.
            assert clock[a][0] == drop[b][0]
            assert paid + clock[a][1] == tick + drop[b][1]
    expected = {"line": (1, 8, 21), "branch": (3, 24, 55)}
    assert tuple(gains[u] for u in (T, P, Y)) == expected[mode]
    return gains, depth


def counter(row):
    """Whole-receiver counter at setup (t=0) and each subsequent closing receipt."""
    assert row["bid"] is None
    ports = row["graph"][str(O)][1]
    hit, pilot = (bytes([3 + ports.index(u)]) for u in (R, K))
    bins = []
    for stage in ("setup", "books"):
        page = bytes.fromhex(row[stage][str(O)])
        pieces = page.split(pilot)
        assert pieces.pop() == b"" and all(p == hit * len(p) for p in pieces)
        for u, mark in ((R, hit), (K, pilot)):
            ready = row["graph"][str(u)][0].index(O)
            assert page.count(mark) == bytes.fromhex(row[stage][str(u)]).count(ready)
        if stage == "setup":
            assert len(pieces) == 1
        bins.extend(map(len, pieces))
    return list(accumulate(bins))


def verify(row, blank, mode, dose, gains, fixture):
    assert row["initial"] == blank["initial"] and row["graph"] == blank["graph"]
    assert all(row["graph"][str(u)][0] == fixture["graph"][str(u)][0]
               for u in (*WORKERS[mode], K, O))
    assert all(row["initial"][str(u)][0] == 1 for u in WORKERS[mode])
    a, b = counter(row), counter(blank)
    delta = [x - y for x, y in zip(a, b, strict=True)]
    period = PERIOD[mode]
    assert len(delta) == 1 + 21 + 2 * period
    target = sum(n * gains[mode].get(u, 0) for u, n in dose.items())
    # Two full windows plus their boundary. Any phase origin after entry works.
    assert delta[21:-period] == delta[21 + period:]
    assert sum(delta[21:21 + period]) == target
    return delta


def main():
    primary = read_books("books")
    sample = primary["3/1"]["rows"]
    gains = {}
    fixture = {mode: sample[f"{mode}/{P}"]["parked"] for mode in WORKERS}
    for mode in WORKERS:
        gains[mode], depth = certify(mode, fixture[mode])
        print(mode, "gain numerators", list(gains[mode].values()),
              "period", PERIOD[mode], "worst transient", depth)

    checked = 0
    for case in primary.values():
        for key, rows in case["rows"].items():
            mode, site = key.split("/")
            buyer = int(site)
            doses = {"release": {buyer: 1}, "replacement": {buyer: 1},
                     "standardT": {T: 1}, "standardR": {R: 1}, "twelve": {buyer: 12}}
            for arm, dose in doses.items():
                if arm in rows:
                    verify(rows[arm], rows["parked"], mode, dose, gains, fixture[mode])
                    checked += 1

    challenges = {
        "batches": {"three-P": {P: 3}, "eight-Y": {Y: 8}, "414-P": {P: 414},
                    "three-P-one-Y": {P: 3, Y: 1}},
        "counts": {"T": {T: 1}, "N": {N: 1}, "nineteen-P": {P: 19},
                   "mixture": {T: 5, Y: 7, N: 7}, "substitute": {T: 5, Y: 6, N: 7, P: 1},
                   "four-P-seven-Y": {P: 4, Y: 7}, "seven-P-four-Y": {P: 7, Y: 4}},
    }
    for file, doses in challenges.items():
        for case, data in read_books(file).items():
            for mode, rows in data["rows"].items():
                for arm, dose in doses.items():
                    delta = verify(rows[arm], rows["empty"], mode, dose, gains, fixture[mode])
                    checked += 1
                    if arm == "414-P" and case == "3/1":
                        print(mode, arm, "counter lead at setup and inquiry 21", delta[0], delta[21])
    print("matched science counter comparisons", checked)


if __name__ == "__main__":
    assert __debug__
    main()
