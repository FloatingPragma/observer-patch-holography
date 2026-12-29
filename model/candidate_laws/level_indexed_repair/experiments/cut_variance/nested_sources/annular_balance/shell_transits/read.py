"""Read all balanced paid entrances and exits, with independent gate-clock origins."""

from argparse import ArgumentParser
from collections import Counter, deque
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def domains(ann):
    config = load(ann.parents[1] / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in config["sites"].items()}
    rims = run_path(str(ann.parents[1] / "shared/measure.py"))["rims"]
    balls = list(rims(sites, config["sink"]))
    return sites, {
        "inner": balls[4][0] - balls[3][0],
        "outer": balls[5][0] - balls[4][0],
        "joined": balls[5][0] - balls[3][0],
    }


def key(edge):
    return ">".join(map(str, edge))


def components(region, sites):
    available = region.copy()
    sizes = []
    while available:
        pending = [available.pop()]
        count = 0
        while pending:
            u = pending.pop()
            count += 1
            for v in sites[u]["near"]:
                if v in available:
                    available.remove(v)
                    pending.append(v)
        sizes.append(count)
    return sorted(sizes)


def window(peer, row, name, direction, region, bands):
    words = {
        int(h): deque(bytes.fromhex(v))
        for h, v in row["records"][f"{name}/{direction}"].items()
    }
    origins = {int(h): n for h, n in row["credits"].items()}
    clock = origins.copy()
    tickets = {int(h): v.copy() for h, v in row["ordinals"].items()}
    contacts = {(g, u) for u in region for g in peer[u]["near"] if g not in region}
    gates = sorted({g for g, u in contacts}, reverse=direction == "descending")
    counters = {g: {"start": [], "end": []} for g in gates}
    paths = {}
    visits = Counter()
    local_waits = Counter()
    all_turns = Counter()
    for g in gates:
        for _ in range(3):
            home = g
            trail = []
            while True:
                out = words[home].popleft()
                port = out & 7
                assert port < 3
                recv = peer[home]["near"][port]
                at_send = clock[home]
                tickets[home][port] += 1
                ordinal = tickets[home][port]
                assert recv in peer
                ack = words[recv].popleft()
                assert (ack >> 3) == (out >> 3)
                assert (ack & 7) == 3 + peer[recv]["priority"].index(home)
                clock[recv] += 1
                if home == g:
                    all_turns[home, port] += 1
                    if recv not in region:
                        break
                    entry = (home, recv)
                    assert key(entry) not in paths
                    counters[g]["start"].append(at_send - origins[g])
                else:
                    # Compare the arrival and next departure on this same home’s clock.
                    local_waits[at_send - trail[-1][-1]] += 1
                    visits[home, recv] += 1
                trail.append((home, recv, ordinal, out >> 3, at_send, clock[recv]))
                if recv not in region:
                    counters[recv]["end"].append(clock[recv] - origins[recv])
                    occupation = [sum(a in b for a, *_ in trail) for b in bands]
                    paths[key(entry)] = dict(
                        exit=key((home, recv)),
                        occupation=occupation,
                        callerDate=trail[0][-2],
                        catcherDate=trail[-1][-1],
                        sameClockTicks=trail[-1][-1] - trail[0][-2]
                        if recv == g
                        else None,
                        tickets=[list(t[:4]) for t in trail],
                    )
                    break
                home = recv
    assert local_waits == Counter({0: 3 * len(region)})
    assert all_turns == Counter({(g, d): 1 for g in gates for d in range(3)})
    assert all(not q for q in words.values())
    assert set(paths) == {key(c) for c in contacts}
    assert Counter(x["exit"] for x in paths.values()) == Counter(
        {key((u, g)): 1 for g, u in contacts}
    )
    assert visits == Counter({(u, v): 1 for u in region for v in peer[u]["near"]})
    sums = {}
    for g, dates in counters.items():
        inside = len(set(peer[g]["near"]) & region)
        assert len(dates["start"]) == len(dates["end"]) == inside
        sums[g] = sum(dates["end"]) - sum(dates["start"])
        # Independent origin control, changing by a different amount at each gate.
        shift = (7 * g - 19) * 133
        assert sums[g] == sum(x + shift for x in dates["end"]) - sum(
            x + shift for x in dates["start"]
        )
    clocks = {
        k: v["sameClockTicks"]
        for k, v in paths.items()
        if v["sameClockTicks"] is not None
    }
    return dict(
        inlets=len(paths),
        sameClock=clocks,
        gateSums=sums,
        gateRelativeDates=counters,
        localReceiptWaitHistogram=dict(local_waits),
        summedGateCredits=sum(sums.values()),
        countsByShell=[sum(n for (u, _), n in visits.items() if u in b) for b in bands],
        meanInteriorIssues=str(Fraction(sum(visits.values()), len(contacts))),
        inletOccupations=paths,
    )


def compare(a, b):
    patha, pathb = (d["inletOccupations"] for d in (a, b))
    assert patha.keys() == pathb.keys()

    def changed(field):
        return [k for k in sorted(patha) if patha[k][field] != pathb[k][field]]

    comparable = sorted(a["sameClock"].keys() & b["sameClock"].keys())
    same = [k for k in comparable if a["sameClock"][k] != b["sameClock"][k]]
    return {
        "changedExits": changed("exit"),
        "changedShellExposures": changed("occupation"),
        "changedGateSum": [
            g for g in sorted(a["gateSums"]) if a["gateSums"][g] != b["gateSums"][g]
        ],
        "deltaSummedGateCredits": b["summedGateCredits"] - a["summedGateCredits"],
        "changedMatchedSameCallerEchoTicks": same,
        "changedGateRelativeDateLists": [
            g
            for g in sorted(a["gateSums"])
            if a["gateRelativeDates"][g] != b["gateRelativeDates"][g]
        ],
        "changedTicketChains": changed("tickets"),
    }


def run(ann):
    sites, regions = domains(ann)
    records = load(HERE / "books.json.gz")
    trials = {}
    for setting, row in records.items():
        for name, region in regions.items():
            for order in ("ascending", "descending"):
                trials[f"{setting}/{name}/{order}"] = window(
                    sites,
                    row,
                    name,
                    order,
                    region,
                    (regions["inner"], regions["outer"]),
                )
    cases = {}
    for name in regions:
        for seed in (1500, 1502):
            for donor in (0, 3):
                for order in ("ascending", "descending"):
                    a, b = (
                        trials[f"{seed}/{mask}/{donor}/{name}/{order}"]
                        for mask in (5, 7)
                    )
                    cases[f"background/{seed}/{donor}/{name}/{order}"] = compare(a, b)
            for mask in (5, 7):
                for order in ("ascending", "descending"):
                    a, b = (
                        trials[f"{seed}/{mask}/{donor}/{name}/{order}"]
                        for donor in (0, 3)
                    )
                    cases[f"donor/{seed}/{mask}/{name}/{order}"] = compare(a, b)
                for donor in (0, 3):
                    a, b = (
                        trials[f"{seed}/{mask}/{donor}/{name}/{order}"]
                        for order in ("ascending", "descending")
                    )
                    cases[f"order/{seed}/{mask}/{donor}/{name}"] = compare(a, b)
    # The whole crossing observation, including absolute ticket dates and every
    # tagged route, is equal between the two backgrounds. Retain the sole
    # distinction in the complete books, including payments that miss the shell.
    for seed in (1500, 1502):
        for donor in (0, 3):
            older, newer = (records[f"{seed}/{b}/{donor}"]["records"] for b in (5, 7))
            for label, a in older.items():
                b = newer[label]
                changed = {int(h) for h in a.keys() | b.keys() if a.get(h) != b.get(h)}
                assert changed == (set() if label.startswith("inner/") else {4})
                assert (
                    trials[f"{seed}/5/{donor}/{label}"]
                    == trials[f"{seed}/7/{donor}/{label}"]
                )
    assert all(set(w["sameClock"].values()) == {1} for w in trials.values())
    all_components = {n: components(r, sites) for n, r in regions.items()}
    assert all_components == {
        "inner": [1] * 15,
        "outer": [1] * 20,
        "joined": [2, 2, 2, 5, 5, 5, 7, 7],
    }
    for mask in (5, 7):
        for donor in (0, 3):
            for order in ("ascending", "descending"):
                trial = trials[f"1502/{mask}/{donor}/inner/{order}"]
                assert trial["gateRelativeDates"][57] == {
                    "start": [0, 0] if donor == 0 else [1, 1],
                    "end": [1, 2],
                }
                routes = trial["inletOccupations"]
                call = routes["57>34"]
                assert call["tickets"][0] == [57, 34, 640, 31]
                assert call["callerDate"] == (1915 if donor == 0 else 1916)
                ret = next(v for v in routes.values() if v["exit"] == "34>57")
                assert ret["tickets"][-1] == [34, 57, 642, 31]
                if order == "descending":
                    assert ret is routes["19>34"] and ret["catcherDate"] == 1917
                else:
                    assert ret is call and ret["sameClockTicks"] == 1
    return dict(components=all_components, windows=trials, comparisons=cases)


if __name__ == "__main__":
    a = ArgumentParser(description=__doc__)
    a.add_argument("--area", type=Path)
    a.add_argument("--record", action="store_true")
    o = a.parse_args()
    if not __debug__:
        a.error("Enable assertions.")
    ann = o.area or next(p for p in HERE.parents if p.name == "annular_balance")
    result = run(ann.resolve())
    encoded = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "readings.json.gz"
    if o.record:
        path.write_bytes(gzip.compress(encoded, mtime=0))
    assert gzip.decompress(path.read_bytes()) == encoded
    print(
        "Verified all 48 windows, entrants, first exits, directed occupations and gate clocks."
    )
