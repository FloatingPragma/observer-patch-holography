"""Verify bilateral books and all bounds without NumPy, a compiler or a simulator."""

import argparse
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from bound import minimum  # noqa: E402
from layout import CASES, CHART, DATA, DIST, PAIRS, SITES, arms, paths, point, proposals  # noqa: E402


def clear(state, grant, priority, books):
    """Check every recorded word, both ends and lane order on the surveyed contacts."""
    loads, doors, masks, lane = state
    loads, doors, masks = loads.copy(), doors.copy(), masks.copy()
    for u in grant:
        loads[u] += 1
    tape = defaultdict(bytearray)
    idle = 0
    while idle < 2:
        incoming = defaultdict(dict)
        issues = 0
        for u in range(lane, len(CHART), 2):
            for _ in range(min(3, loads[u] - 1)):
                k = doors[u]
                v = CHART[u][k]
                tape[u].append(8 * masks[u] + k)
                loads[u] -= 1
                doors[u] = (k + 1) % 3
                issues += 1
                if v is not None:
                    assert u not in incoming[v]
                    incoming[v][u] = masks[u]
        for v, papers in incoming.items():
            for slot, u in enumerate(priority[v]):
                if u in papers:
                    mark = papers.pop(u)
                    tape[v].append(8 * mark + slot + 3)
                    masks[v] |= mark
                    loads[v] += 1
            assert not papers
        lane ^= 1
        idle = 0 if issues else idle + 1
    assert {str(u): words.hex() for u, words in tape.items()} == books
    return loads, doors, masks, lane


def plain(tape):
    return {u: [w % 8 for w in bytes.fromhex(seq)] for u, seq in tape.items()}


def audit(triple, hands, batches, twin, priority):
    """Read the first local receipt. Neither the route length nor the bit selects it."""
    s, *ends = triple
    assert len(twin) == 2
    zeros = twin[0]
    readings = []
    bill = {}
    for bit, trial in enumerate(twin):
        holdings = [int(u not in ends) for u in SITES]
        doors = [
            hands.get(u, next(k for k, v in enumerate(CHART[u]) if v is not None))
            for u in SITES
        ]
        state = holdings, doors, [bit * int(u == s) for u in SITES], 0
        sent, got = Counter(), Counter()
        words = defaultdict(list)
        for i, (grant, page) in enumerate(zip(batches, trial["release"], strict=True)):
            state = clear(state, grant, priority, page)
            assert plain(page) == plain(zeros["release"][i])
            for site, seq in page.items():
                u = int(site)
                for word in bytes.fromhex(seq):
                    mask, slot = divmod(word, 8)
                    if slot < 3:
                        v = CHART[u][slot]
                        sent[u, v, mask] += 1
                        words[u].append(f"to {v} ({mask})")
                    else:
                        v = priority[u][slot - 3]
                        got[v, u, mask] += 1
                        words[u].append(f"from {v} ({mask})")
        assert sent == got and all(n == 1 for n in state[0])
        answers = []
        for u in ends:
            (receipt,) = [
                w
                for page in trial["release"]
                for w in bytes.fromhex(page.get(str(u), ""))
            ]
            assert 3 <= receipt % 8 < 6
            answers.append(receipt // 8)
        if not bit:
            assert not any(answers)
        readings.append(answers)
        assert set(trial["bids"]) == (
            {str(u) for u in ends} if len(ends) == 2 else set()
        )
        for site, bid in trial["bids"].items():
            u = int(site)
            clear(state, [u], priority, bid)
            assert plain(bid) == plain(zeros["bids"][site])
            # With no bid the settled bank cannot issue. The first new issue
            # must now be seen by the fixed neighbour on its own next receipt.
            first = bytes.fromhex(bid[site])[0] % 8
            assert first == doors[u] and first < 3
            v = CHART[u][first]
            w = bytes.fromhex(bid[str(v)])[0]
            assert 3 <= w % 8 < 6 and priority[v][w % 8 - 3] == u
            bill[u] = 1  # One admitted unit achieved the job after complete clearance.
    return {
        "cost": sent.total(),
        "copies": readings[1],
        "bid": [bill[u] for u in ends if u in bill],
        "gate": words[arms(triple)[0][-1]] if len(ends) == 2 else [],
        "work": {site: plain(bid) for site, bid in twin[1]["bids"].items()},
        "traffic": sorted((u, v, n) for (u, v, _), n in sent.items()),
    }


def prediction(triple):
    """Classify all ways to use at most seven payments by the branch vertex."""
    s, b, c = triple
    # Six disjoint unit cut constraints. Half of each pair path attains six.
    cuts = set()
    used = Counter()
    for u in triple:
        for radius in (0, 1):
            cut = frozenset(
                (x, y)
                for x in SITES
                for y in CHART[x]
                if y is not None and DIST[u][x] <= radius < DIST[u][y]
            )
            assert cut and not cuts.intersection(tuple(sorted(e)) for e in cut)
            cuts.update(tuple(sorted(e)) for e in cut)
    for x, y in ((s, b), (b, c), (c, s)):
        path = next(paths(x, y))
        assert len(path) == 5
        used.update(tuple(sorted(e)) for e in zip(path, path[1:]))
    assert used.total() == 12 and set(used) <= cuts
    price = min(sum(DIST[x][u] for u in triple) for x in SITES)
    assert price in (6, 7)
    if s % 2:
        return price, 8
    for j in CHART[s]:
        if j is not None and DIST[j][b] == DIST[j][c] == 3:
            for p in paths(j, b):
                for q in paths(j, c):
                    if set(p) & set(q) == {j}:
                        return price, 7
    for j in SITES:
        if all(DIST[j][u] == 2 for u in triple):
            for reader in (b, c):
                for _, u, v in paths(j, reader):
                    if CHART[u][(CHART[u].index(j) + 1) % 3] == v:
                        return price, 7
    return price, 8


def check():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(data) == {"ordinary", "reversed"}
    result = {}
    for key, panel in data.items():
        priority = DATA[key]["priority"]
        seen = set()
        for s, t in PAIRS:
            label = f"pair/{s}/{t}"
            seen.add(label)
            test = audit(
                (s, t), point([next(paths(s, t))]), ((s,),), panel[label], priority
            )
            assert test["cost"] == 4 and test["copies"] == [1]
        rows = {}
        for tag, triple in CASES.items():
            profiles = {}
            for name, hands, batches in proposals(triple):
                label = f"{tag}/{name}"
                seen.add(label)
                profiles[name] = audit(triple, hands, batches, panel[label], priority)
            tree, free = prediction(triple)
            later = profiles["late"]
            earlier = profiles["early"]
            assert later["copies"] == [1, 1] and earlier["copies"].count(1) == 1
            assert later["cost"] == tree
            assert all(r["bid"] == [1, 1] for r in profiles.values())
            for mode in ("early", "together"):
                assert profiles[mode]["work"] == later["work"]
                assert profiles[mode]["traffic"] == later["traffic"]
            assert profiles["direct"]["cost"] == 8 and profiles["direct"]["copies"] == [
                1,
                1,
            ]
            successful = {
                k: r["cost"]
                for k, r in profiles.items()
                if k not in ("early", "late") and r["copies"] == [1, 1]
            }
            assert min(successful.values()) == free
            if key == "ordinary":
                assert minimum(CHART, *triple) == free
            rows[tag] = {
                "terminals": list(triple),
                "tree": tree,
                "free": free,
                "cheapestFree": [k for k, cost in successful.items() if cost == free],
                "grantPerProbe": later["bid"],
                "modes": {
                    k: {f: r[f] for f in ("cost", "copies", "gate")}
                    for k, r in profiles.items()
                },
            }
        assert seen == set(panel)
        result[key] = rows
    a, b = result["ordinary"], result["reversed"]
    for tag in CASES:
        for field in ("terminals", "tree", "free", "cheapestFree", "grantPerProbe"):
            assert a[tag][field] == b[tag][field]
        for name, profile in a[tag]["modes"].items():
            assert profile["copies"] == b[tag]["modes"][name]["copies"]
            assert profile["cost"] == b[tag]["modes"][name]["cost"]
    for tag, expected in (
        ("A/0", (6, 8)),
        ("B/0", (7, 7)),
        ("A/1", (6, 7)),
        ("B/1", (7, 8)),
    ):
        assert (a[tag]["tree"], a[tag]["free"]) == expected
    assert a["A/0"]["modes"]["together"]["copies"] == [1, 0]
    assert a["A/0"]["modes"]["return-27"]["copies"] == [1, 1]
    for flip in (0, 1):
        cube = [a[f"{i:03b}/{flip}"] for i in range(8)]
        assert [x["tree"] for x in cube] == [7, 6, 6, 7, 6, 7, 7, 6]
        assert [x["free"] for x in cube] == (
            [7, 7, 8, 7, 7, 7, 7, 8] if flip else [8] * 8
        )
    # A changed mark on just one receiver's book must be rejected.
    damaged = data["ordinary"]["A/0/late"][1]["release"][0].copy()
    damaged["19"] = bytes([bytes.fromhex(damaged["19"])[0] ^ 8]).hex()
    trial = data["ordinary"]["A/0/late"]
    trial[1]["release"][0] = damaged
    _, hands, batches = next(proposals(CASES["A/0"]))
    try:
        audit(CASES["A/0"], hands, batches, trial, DATA["ordinary"]["priority"])
    except AssertionError:
        pass
    else:
        raise AssertionError("Accepted a changed delivery")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    output = check()
    raw = json.dumps(output, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        with path.open("x") as stream:
            stream.write(raw)
    assert path.read_text() == raw
    print(len(PAIRS), "pair calibrations,", len(CASES), "triples, both priorities.")
    for k, row in output["ordinary"].items():
        print(k, row["terminals"], row["tree"], row["free"], row["cheapestFree"])
