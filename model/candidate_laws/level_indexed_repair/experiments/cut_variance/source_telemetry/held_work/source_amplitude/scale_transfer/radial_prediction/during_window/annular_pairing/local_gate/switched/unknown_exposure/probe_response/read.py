"""Forecast paid paths from earlier issues and compare them with both endpoints."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
from cases import cases, reader  # noqa: E402
from harmonic import potential  # noqa: E402

CALLER = 43


def replay(sites, hands, region, words):
    """Prediction reads only installed contacts and prior local issues."""
    observed, pairs = reader["payments"](sites, words)
    tickets = {tuple(ticket): (tuple(src), tuple(dst)) for ticket, src, dst in pairs}
    h = CALLER
    use = Counter()
    arrivals = Counter()
    versions = Counter()
    path = []
    # The archive supplies an upper bound for checking that the predicted
    # excursion terminated normally. No recorded destination selects a door.
    for _ in range(len(tickets)):
        p = hands[h]
        v = sites[h]["near"][p]
        hands[h] = (p + 1) % 3
        use[h, p] += 1
        ticket = h, p, sites[h]["sent"][p] + use[h, p]
        versions[h] += 1
        send = (
            h,
            sites[h]["debit"] + sites[h]["credit"] + versions[h],
            sites[h]["credit"] + arrivals[h],
        )
        versions[v] += 1
        arrivals[v] += 1
        hit = (
            v,
            sites[v]["debit"] + sites[v]["credit"] + versions[v],
            sites[v]["credit"] + arrivals[v],
        )
        assert tickets[ticket] == (send, hit)
        path.append((ticket, send, hit))
        if v == CALLER or v not in region:
            break
        h = v
    assert len(path) == len(tickets) == observed.total() > 0
    assert path[-1][2][0] == CALLER or path[-1][2][0] not in region
    return path, observed


def verify_turn(middle, initial, region, record):
    sites, hands = middle, initial.copy()
    all_flow = Counter()
    ends, releases = [], []
    for mark, tape in zip(record["marks"], record["flights"], strict=True):
        assert mark == sites[CALLER]["credit"] + sites[CALLER]["debit"]
        w = reader["book"](tape)
        route, flow = replay(sites, hands, region, w)
        releases.append(route)
        ends.append(route[-1][2][0])
        all_flow.update(flow)
        sites = reader["after_source"](sites, w)
    assert len(ends) % 3 == 0
    for k in range(0, len(ends), 3):
        assert {r[0][2][0] for r in releases[k : k + 3]} == set(middle[43]["near"])
    returns = sites[43]["credit"] - middle[43]["credit"]
    assert returns == ends.count(CALLER)
    return sites, ends, releases, all_flow


def audit():
    native = reader["load"](HERE / "books.json.gz")
    marks = reader["load"](HERE.parent / "marks.json.gz")["marks"]
    trials = {}
    grouped = defaultdict(Counter)
    total_steps = held_steps = 0
    long = {}
    reference = None
    for key, cold, cuts, gates, prior, base, raw in cases():
        seed, mask, arm = key.split("/")
        region, rim = cuts[8]
        graph = {h: tuple(cold[h]["near"]) for h in region}
        if reference is None:
            reference = graph
        assert graph == reference
        pre, early = map(reader["book"], (prior, raw["early"]))
        middle = reader["after_source"](base, early)
        hands = {}
        for h in region:
            last = native["coldLastIssues"][seed][str(h)]
            for words in (pre, early):
                for w in words.get(h, b""):
                    port = w & 7
                    if port < 3:
                        assert port == (last + 1) % 3
                        last = port
            hands[h] = (last + 1) % 3
        counts = tuple(b - a for a, b in marks[key])
        assert counts == tuple(len(early.get(h, b"")) for h in gates)
        z = sum(counts) - 6
        batch = native["cases"][key]
        before = middle[43]
        expected = (43, hands[43], before["sent"][hands[43]] + 1)
        _, original = reader["payments"](middle, reader["book"](raw["probes"]))
        assert any(tuple(t) == expected for t, _, _ in original)
        state, ends, routes, flows = verify_turn(middle, hands, region, batch["serial"])
        assert routes[0][0][0] == expected
        steps = flows.total()
        total_steps += steps
        held_steps += steps if seed == "1505" else 0
        backwards, _ = reader["payments"](
            middle, reader["book"](batch["reversed"]["all"])
        )
        assert flows == backwards
        # Repay each original late donor and count the actual crossings
        # after the probes. No probe unit contributes to either science window.
        for name, stop in [
            ("serial", state),
            (
                "reversed",
                reader["after_source"](
                    middle, reader["book"](batch["reversed"]["all"])
                ),
            ),
        ]:
            paid, _ = reader["payments"](stop, reader["book"](batch[name]["late"]))
            late = reader["side_flux"](paid, rim)
            assert sum(counts) + late == 12 and sum(counts) - late == 2 * z
        digest = {
            k: batch["serial"][k] for k in ("before", "after") if k in batch["serial"]
        }
        trials[key] = dict(
            z=z,
            counts=counts,
            paths=[[CALLER] + [hop[2][0] for hop in path] for path in routes],
            landings=ends,
            books=digest,
            early=early,
            routes=routes,
        )
        grouped[seed + "/" + arm].update(
            returns=ends.count(43), transfers=steps, shots=3
        )
        if "long" in batch:
            stop, series, _, f = verify_turn(middle, hands, region, batch["long"])
            out, _ = reader["payments"](stop, reader["book"](batch["long"]["late"]))
            assert sum(counts) + reader["side_flux"](out, rim) == 12
            _, rate, cap = potential(cold, region, CALLER)
            trace = [series[:n].count(CALLER) for n in range(3, 193, 3)]
            assert len(series) == 192
            assert all(abs(t - (i + 1) * rate) <= cap for i, t in enumerate(trace))
            long[key] = dict(totalTransfers=f.total(), returnCounts=trace)
    assert len(trials) == 224
    x, y = (trials["1505/9/" + arm] for arm in ("balanced", "opposed"))
    assert x["counts"] == y["counts"] and x["books"]["before"] == y["books"]["before"]
    assert x["landings"].count(43) == 2 and y["landings"].count(43) == 3
    gates_differ = [
        h for h in gates if x["early"].get(h, b"") != y["early"].get(h, b"")
    ]
    assert gates_differ == [47]
    fork = next(
        (i, j, a, b)
        for i, (r, s) in enumerate(zip(x["routes"], y["routes"], strict=True), 1)
        for j, (a, b) in enumerate(zip(r, s), 1)
        if a[2][0] != b[2][0]
    )
    assert fork[2][1][0] == fork[3][1][0]
    a, b = (trials["1504/0/" + arm] for arm in ("core", "coreReversed"))
    assert (
        a["books"] == b["books"]
        and [a["z"], b["z"]] == [2, 1]
        and a["paths"] == b["paths"]
    )
    return dict(
        totalSerialTransfers=total_steps,
        heldSerialTransfers=held_steps,
        perArm={k: dict(m) for k, m in grouped.items()},
        long=long,
        pairedHeld=dict(
            aperture=dict(zip(gates, x["counts"], strict=True)),
            source=x["z"],
            prelaunch43=x["books"]["before"],
            gateThatSawDifferentPayers=gates_differ[0],
            gateWords=[list(row["early"][47]) for row in (x, y)],
            firstFork=dict(release=fork[0], hop=fork[1], ticketsAndLocalDates=fork[2:]),
            routes=[row["paths"] for row in (x, y)],
        ),
        indistinguishableAt43=dict(
            arms=["1504/0/core", "1504/0/coreReversed"],
            currents=[a["z"], b["z"]],
            sameBooks=a["books"],
            sameTracks=a["paths"],
        ),
        harmonic=dict(
            interior=len(region),
            meanReturnsPerTurn=str(rate),
            maxAbsoluteDiscrepancy=str(cap),
        ),
    )


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Assertions required")
    data = json.dumps(audit(), indent=2, sort_keys=True) + "\n"
    dest = HERE / "readings.json"
    if args.record:
        dest.write_text(data)
    assert dest.read_text() == data
    print(
        "224 complete turns, opposite service controls, held return records and the asymptotic response verified."
    )
