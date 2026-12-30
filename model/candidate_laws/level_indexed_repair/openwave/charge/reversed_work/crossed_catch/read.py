"""Read the priced challenge from bilateral notebooks and independent bid standards."""

from collections import Counter, deque
from functools import cache
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PI = HERE.parents[3] / "experiments/particle_identification"
OPT = PI / "energy/rest_pair/optical_x/two_analysers"
METER = run_path(str(PI / "photon/charged_target/converted_pair/opened_x_read.py"))
FLIGHT = run_path(str(OPT / "read.py"))
peers = cache(METER["peers"])
X, D, L, R, OUTER = 32676889, 32676894, 32676876, 32676866, 32670725
W, K = peers(L)[:2]
load = METER["load"]


def audit(arm, chart):
    words = {int(k): deque(bytes.fromhex(s)) for k, s in arm["books"].items()}
    for event in arm["events"]:
        kind, u, *end = event
        if kind == "paid":
            (v,) = end
            a = words[u].popleft()
            b = words[v].popleft()
            assert a // 8 == b // 8
            assert a % 8 == peers(u).index(v) == chart[str(u)][0].index(v)
            assert b % 8 == 3 + chart[str(v)][1].index(u)
        elif kind == "grant":
            assert len(end) == 1 and end[0] in (1, 2)
        else:
            assert kind == "refused" and not end
    assert not any(words.values())


def zero_one(events, u):
    [refusal, grant, ticket] = events
    assert refusal == ["refused", u] and grant == ["grant", u, 1]
    assert ticket[:2] == ["paid", u]
    return ticket[2]


def read():
    archive = load(HERE / "books.json.gz")
    original = load(OPT / "books.json.gz")
    # The standard is fitted before looking at either source or the priced X jobs.
    h = METER["calibrate"](
        load(PI / "photon/charged_target/converted_pair/opened_x.json.gz")["settings"]
    )
    charges = {}
    for v in peers(X):
        k = peers(X).index(v)
        value = METER["BASE"]["value"]
        charges[v] = value(X, (1, k), h) - value(X, (1, 0), h)
    assert (charges[D], charges[R]) == (1, -1)
    assert charges[D] - charges[R] == h[D] - h[X] == 2
    assert all(FLIGHT["path_and_doors"](s)[-2:] == [D, X] for s in (-1, 1))

    prices, patterns = {}, {}
    for key, row in archive.items():
        sense, late, sender, mode = key.split("/")
        sense, late, sender = map(int, (sense, late, sender))
        ref = original[f"{sense}/1"]["rows"]["0/0"]["books"]
        assert row["opening"][str(X)] == ref[str(X)]
        assert (
            len(bytes.fromhex(ref[str(X)])) == 1
            and bytes.fromhex(ref[str(X)])[0] // 8 == 1
        )
        assert all(not row["opening"][str(u)] for u in (L, R, OUTER))
        for arm in (row, row["probe"], row["source"]):
            audit(arm, row["chart"])
        p, s, b = row["cuts"]
        events = row["events"]
        prep, source, trial, jobs = events[:p], events[p:s], events[s:b], events[b:]
        expected = [["grant", L, 2], ["grant", X, 1], ["paid", L, W]]
        if late:
            expected += [["paid", L, K]]
        expected += [
            ["paid", X, L],
            ["paid", L, X] if late else ["paid", L, K],
            ["paid", X, D] if late else ["refused", X],
        ]
        assert prep == expected
        if mode == "preset":
            assert source == [["grant", OUTER, 1], ["grant", R, 1]]
        else:
            assert source == [
                ["grant", sender, 2],
                ["paid", sender, OUTER if sender == R else R],
            ]
        product = zero_one(row["probe"]["events"], X)
        response = zero_one(row["source"]["events"], R)
        assert product in (R, D) and response in (X, OUTER)
        assert charges[product] == (-1 if late else 1)
        assert response == (X if sender == R else OUTER)
        predicted_return = int(product == R and response == X and mode != "blocked")
        assert trial == [["grant", X, 1], ["paid", X, product]] + (
            []
            if mode == "blocked"
            else [["paid", R, response]]
            if product == R
            else [["refused", R]]
        )
        # Each free bid is followed either by payment or by the least successful positive bid.
        queue = deque(jobs)
        costs, destinations = [], []
        while queue:
            step = queue.popleft()
            costs.append(int(step[0] == "refused"))
            if costs[-1]:
                assert step == ["refused", X] and queue.popleft() == ["grant", X, 1]
                step = queue.popleft()
            assert step[:2] == ["paid", X]
            destinations.append(step[2])
        assert len(costs) == 3 and set(destinations) == set(peers(X))
        measured = sum(costs)
        assert measured == 3 - predicted_return
        net_to_others = sum(
            (step[1] == X) - (step[2] == X)
            for step in trial + jobs
            if step[0] == "paid"
        )
        assert net_to_others == 1 + measured
        prices[sense, charges[product], sender, mode] = measured
        # Compare the actual colored bilateral pages after source commissioning.
        # Historical ordinals at the two source observers can distinguish commissioning.
        old = Counter(u for e in events[:s] if e[0] == "paid" for u in e[1:])
        suffix = {
            int(u): bytes.fromhex(w)[old[int(u)] :]
            for u, w in row["books"].items()
            if len(bytes.fromhex(w)) > old[int(u)]
        }
        patterns[sense, late, sender, mode] = (trial, jobs, suffix, row["source"])
    assert len(archive) == len(prices) == 24
    for s in (-1, 1):
        for mode in ("crossed", "blocked", "preset"):
            # The charge-independent circulation s=-1 is the withheld flight.
            panel = [
                prices[s, q, sender, mode] for q in (1, -1) for sender in (R, OUTER)
            ]
            assert panel == ([3, 3, 3, 3] if mode == "blocked" else [3, 3, 2, 3])
            assert panel[0] + panel[3] - panel[1] - panel[2] == (
                0 if mode == "blocked" else 1
            )
        for late in (0, 1):
            for payer in (R, OUTER):
                assert (
                    patterns[s, late, payer, "crossed"]
                    == patterns[s, late, payer, "preset"]
                )
    return prices


if __name__ == "__main__":
    assert __debug__
    read()
    print(
        "X's pre-source signed changes differ by 2 at equal one-grant bid. Both flight senses reproduce the 3, 3 / 2, 3 price matrix."
    )
    print(
        "The crossed contrast is one grant; it vanishes with R held and survives a source-free detector opening. All 24 panels pass."
    )
