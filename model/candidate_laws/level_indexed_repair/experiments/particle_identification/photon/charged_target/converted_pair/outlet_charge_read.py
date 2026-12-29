"""Read an oriented signed balance from six named outlet books and paid local prices.

The two exterior Z receivers contribute +3/2 each, both D receivers −3/2,
and both W receivers zero. These gains specify the comparison and its unit.
Each isolated release is compared with its own opening and priced next doors.
"""

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
J = run_path(str(HERE / "joint_star_read.py"))
load, peers = J["load"], J["peers"]
NSTAR = J["STAR"]
N, Z, D, W = NSTAR
H = {N: 0, Z: 1, D: -1, W: 0}


def outlets(star):
    hub, *leaves = star
    senders = {v: u for u in leaves for v in peers(u) if v != hub}
    assert len(senders) == 6 and set(senders).isdisjoint(star)
    assert set(peers(hub)) == set(leaves)
    return senders


WEIGHT = H | {v: Fraction(3, 2) * H[u] for v, u in outlets(NSTAR).items()}


def value(u, state):
    stock, door = state
    return H[u] * stock + sum(H[u] - WEIGHT[v] for v in peers(u)[:door])


def counts(star, source):
    return {
        v: 3 if source == star[0] else (7 if u == source else 1)
        for v, u in outlets(star).items()
    }


def signed(tally):
    return sum(WEIGHT[v] * n for v, n in tally.items())


def calibrate():
    """Each 18-grant batch pays the same six counts from every full hand tuple."""
    for u in NSTAR:
        assert 3 * H[u] == sum(WEIGHT[v] for v in peers(u))
        for k, v in enumerate(peers(u)):
            assert value(u, (1, (k + 1) % 3)) + WEIGHT[v] == value(u, (2, k))
    for star in (NSTAR, J["COLD"]["STAR"]):
        for source in star:
            restored = 0
            for start in product(range(3), repeat=4):
                door = dict(zip(star, start, strict=True))
                seen = Counter()
                for _ in range(18):
                    u = source
                    while u in door:
                        v = peers(u)[door[u]]
                        door[u] = (door[u] + 1) % 3
                        u = v
                    seen[u] += 1
                assert seen == counts(star, source)
                restored += tuple(door[u] for u in star) == start
            assert restored == 54
            if star == NSTAR:
                assert signed(counts(star, source)) / 18 == H[source]
    assert 2 * H[Z] - H[D] == 3 and H[W] == H[N] == 0


def optical(data):
    """Compare paid holdings/doors and the bilateral path on each optical cut."""
    original = load(HERE.parent / "recoil_spectrum/books.json.gz")
    read_prefix = J["COLD"]["BASE"]["BASE"]["decode_prefix"]
    cases = ("blank", "miss", "flight", "last", "capture", "bypass")
    assert set(data["trials"]) == {
        f"{turn}/{case}" for turn in (-1, 1) for case in cases
    }
    for key, row in data["trials"].items():
        turn, case = key.split("/")
        source, routes = J["routes"](int(turn), case, original)
        assert row["start"] == source and row["books"] == row["prefixes"]["final"]
        assert row["prices"].keys() == row["prefixes"].keys() == routes.keys()
        cold = J["price_panel"](row["prices"]["base"])
        base = {u: value(u, cold[u]) for u in NSTAR}
        assert base == {
            N: 0,
            Z: 1,
            D: Fraction(1 if case == "capture" else -1, 2),
            W: 0,
        }
        for cut, path in routes.items():
            assert path == read_prefix(row["prefixes"][cut], source)
            predicted = base.copy()
            ingress = egress = 0
            assert not path or path[0] not in H
            for u, v in zip(path, path[1:]):
                if u in H:
                    predicted[u] -= WEIGHT[v]
                    if v not in H:
                        egress += WEIGHT[v]
                if v in H:
                    predicted[v] += H[v]
                    if u not in H:
                        ingress += H[v]
            st = J["price_panel"](row["prices"][cut])
            actual = {u: value(u, st[u]) for u in NSTAR}
            assert actual == predicted
            assert sum(actual.values()) - sum(base.values()) == ingress - egress
            change = {u: x - base[u] for u, x in actual.items() if x != base[u]}
            assert change == ({D: -1} if D in path else {})
            if D in path:
                assert (st[D][0], st[N][0]) == (
                    1 + int(case != "capture") - int(N in path),
                    int(N in path),
                )


def priced(panel, star):
    assert set(map(int, panel)) == set(star)
    result = {}
    for u in star:
        free, rescue, last = panel[str(u)]
        assert rescue in (1, 2) and (not free or rescue == 1)
        k = (free or [last])[0][0]
        assert k in range(3)
        for i, (door, ticket) in enumerate([*free, last]):
            assert door == (k + i) % 3 and ticket == J["COLD"]["from_payer"](
                u, peers(u)[door]
            )
        result[u] = (len(free) + 2 - rescue, k)
    return result


def batch(row, star, dose):
    ground = outlets(star)
    assert set(row) == {"opening", "final", "exits", "internal"}
    assert set(map(int, row["exits"])) == set(ground)
    assert set(map(int, row["internal"])) == set(star)
    opening = priced(row["opening"], star)
    final = priced(row["final"], star)
    sent = Counter()
    arrived = Counter()
    for u, (initial, k) in opening.items():
        assert initial == 1
        holding = initial + dose.count(u)
        for t in bytes.fromhex(row["internal"][str(u)]):
            if t < 3:
                assert k == t and holding >= 2
                sent[u, peers(u)[k]] += 1
                k = (k + 1) % 3
                holding -= 1
            else:
                matched = [
                    p
                    for p in star
                    if u in peers(p) and J["COLD"]["from_payer"](p, u) == t
                ]
                assert len(matched) == 1
                arrived[matched[0], u] += 1
                holding += 1
        assert final[u] == (holding, k) and holding == 1
    tally = Counter()
    for v, u in ground.items():
        word = bytes.fromhex(row["exits"][str(v)])
        assert all(t == J["COLD"]["from_payer"](u, v) for t in word)
        tally[v] = len(word)
        arrived[u, v] += len(word)
    assert sent == arrived and sum(tally.values()) == len(dose)
    if star == NSTAR:
        delta = sum(value(u, final[u]) - value(u, opening[u]) for u in star)
        assert delta + signed(tally) == sum(H[u] for u in dose)
    return tally, sent


def flux(data):
    assert set(data) == {"settings"}
    rows = data["settings"]
    checked = set()
    for name, star in (("C", J["COLD"]["STAR"]), ("N", NSTAR)):
        hub, *leaves = star
        menu = {str(u): [u] * 18 for u in star} | {"hub3": [hub] * 3, "three": leaves}
        for case in ("blank", "flight", "last"):
            prefix = f"{name}/{case}/"
            opening = rows[prefix + "hub3"]["opening"]
            results = {}
            for setting, dose in menu.items():
                key = prefix + setting
                row = rows[key]
                checked.add(key)
                assert row["opening"] == opening
                tally, issued = batch(row, star, dose)
                if setting.isnumeric():
                    assert row["opening"] == row["final"]
                    assert tally == counts(star, int(setting))
                results[setting] = issued
            triple, distributed = (rows[prefix + k] for k in ("hub3", "three"))
            assert (
                triple["exits"] == distributed["exits"]
                and triple["final"] == distributed["final"]
            )
            extra = Counter({(hub, u): 1 for u in leaves})
            assert results["hub3"] == results["three"] + extra
    assert set(rows) == checked and len(checked) == 36


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    calibrate()
    optical(load(HERE / "paired_star.json.gz"))
    flux(load(HERE / "outlet_flux.json.gz"))
    print("Six paid outlets give signed readings per admission Z +1, D −1, W 0, N 0.")
    print("The optical flight leaves −1 at D while one unit of work reaches N.")
    print(
        "On both stars, three hub grants and one per leaf agree on all exits and final prices."
    )
