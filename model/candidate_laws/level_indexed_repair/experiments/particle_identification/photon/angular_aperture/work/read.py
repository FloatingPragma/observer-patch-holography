"""Read bilateral task receipts and pulse ordering without importing the simulator."""

from collections import Counter, defaultdict
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent


def load(path):
    return json.load(gzip.open(path, "rt"))


def read(books, rosters):
    issued, received = Counter(), Counter()
    for name, hexes in books.items():
        u = int(name)
        doors = rosters[name]
        for w in bytes.fromhex(hexes):
            assert w < 6
            if w < 3:
                issued[u, doors[w]] += 1
            else:
                received[sorted(doors)[w - 3], u] += 1
    assert issued == received
    return issued


def work():
    raw = load(HERE / "books.json.gz")
    prior = load(HERE.parent / "books.json.gz")
    thresholds = defaultdict(list)
    for case, run in raw["cases"].items():
        b, final = run["capture"], run["closed"]
        first = read(b, raw["rosters"])
        complete = read(final, raw["rosters"])
        assert all(final[u].startswith(t) for u, t in b.items())
        parts = case.split("/")
        if parts[0] == "flight":
            j, t, a, c = map(int, parts[1:])
            old = read(prior["books"][f"{j}/{t}/{a}"], prior["rosters"])
            del old[167, 160]
            assert first == old and first[1940, 2035] == 1
            deposit = int(j % 3 == a)
            assert first[417, 160] == deposit
        else:
            deposit, c = map(int, parts[1:])
            assert not b
        done = int(final["162"] == "0304")
        assert final["162"] in ("0304", "04")
        assert (
            complete[185, 162] == 1 and complete[167, 162] == complete[160, 167] == done
        )
        assert done == int(deposit + c >= 2)
        if done:
            thresholds["/".join(parts[:-1])].append(c)
    prices = {k: min(v) for k, v in thresholds.items()}
    assert len(prices) == 26 and sorted(Counter(prices.values()).items()) == [
        (1, 13),
        (2, 13),
    ]
    return dict(
        exposures=len(raw["cases"]),
        local_substitute={str(n): prices[f"standard/{n}"] for n in (0, 1)},
        matching_price=1,
        unmatched_price=2,
        paid_task=[167, 162],
        closing_control=[185, 162],
    )


def pair():
    raw = load(HERE / "cadence.json.gz")
    prior = load(HERE.parent / "books.json.gz")
    layout = raw["layout"]
    first = read(prior["books"]["2/1/open"], prior["rosters"])
    del first[167, 160]
    assert first.total() == 16
    second = layout["second"]
    pilot = layout["pilot"][::-1]
    assert len(second) - 1 == 12 and len(pilot) - 1 == 26

    def edges(p):
        return Counter(zip(p, p[1:]))

    def sites(p):
        return {u for e in p for u in e}

    orders = {}
    for key, books in raw["cases"].items():
        d, label = key.split("/")
        n = int(d)
        funding = layout["funding"][: n + 1][::-1]
        assert sites(first) & set(second) == {160, 1940}
        assert sites(first) & set(funding) == set(second) & set(funding) == {1940}
        assert set(pilot) & (sites(first) | set(second) | set(funding)) == {160}
        contacts = read(books, raw["rosters"])
        pred = Counter()
        if label != "pilot":
            pred.update(first)
        if label in ("all", "no-pilot", "two-task"):
            pred.update(edges(second))
            pred.update(edges(funding))
            assert books["1940"] == "000401"
        if label in ("all", "pilot"):
            pred.update(edges(pilot))
        if label.endswith("task"):
            pred[185, 162] += 1
            if label == "two-task":
                pred.update([(160, 167), (167, 162)])
            assert books["162"] == ("0304" if label == "two-task" else "04")
        if label == "all":
            assert not (pred - contacts)
            excess = contacts - pred
            # Follow the one post-receipt payment of 160. It cannot account for a
            # second source pulse or another incoming receipt at the common sensor.
            u = 160
            while excess:
                (e,) = tuple(e for e in excess if e[0] == u)
                assert excess[e] == 1
                u = e[1]
                del excess[e]
                assert u not in (160, 1940)
            assert books["160"] == ("04050003" if n == 8 else "04030005")
            orders[d] = [
                sorted(raw["rosters"]["160"])[w - 3]
                for w in bytes.fromhex(books["160"])
                if w >= 3
            ]
        else:
            assert contacts == pred
    return dict(
        exposures=len(raw["cases"]),
        source=1940,
        source_words_both_settings="000401",
        first_flight_contacts=16,
        second_flight_contacts=12,
        pilot_contacts=26,
        source_funding_contacts=layout["delays"],
        common_160_payer_order=orders,
        work_tasks_one_pulse=0,
        work_tasks_two_pulses=1,
    )


if __name__ == "__main__":
    result = dict(work=work(), two_pulse=pair())
    target = HERE / "readings.json"
    if "--record" in sys.argv:
        target.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    else:
        assert result == json.loads(target.read_text())
    print(
        "90 exposures verified; one unit of local substitution, same task at both pulse spacings."
    )
