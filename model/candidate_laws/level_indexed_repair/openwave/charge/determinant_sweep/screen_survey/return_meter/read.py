"""Check each payment, local refusal, dated substitute and pair contour from the books."""

from collections import Counter, defaultdict
from pathlib import Path
import gzip
import json


HERE = Path(__file__).resolve().parent


def load(path):
    with gzip.open(path, "rt") as handle:
        return json.load(handle)


def parent_route(panel, charts):
    source = 2*panel["start"]
    books = dict(panel["runs"]["1/0"])
    track = [source]
    while True:
        current = track[-1]
        words = bytes.fromhex(books[current])
        side = next(b for b in words if b < 3)
        other = charts[str(current)][0][side]
        if other == source:
            return [u//2 for u in track]
        assert other not in track
        track.append(other)


def inspect(row, mode, case, charts):
    groups = defaultdict(list)
    stocks = Counter()
    hands = {}
    route = case["route"]
    for i, h in enumerate(route):
        for lane in (0, 1):
            u = 2*h+lane
            stocks[u] = 1
            hands[u] = charts[str(u)][0].index(2*route[(i+1) % len(route)]+1-lane)
    track = [2*h+(case["lane"] ^ (i % 2)) for i, h in enumerate(route)]
    source, first, last = track[0], track[1], track[-1]
    clock, = set(charts[str(source)][0]) - {first, last}
    assert clock//2 not in route
    stocks[clock] = 1
    hands[clock] = charts[str(clock)][0].index(source)
    if mode in ("last_payer", "stopped", "dated_substitute"):
        stocks[first] = 0
    standard_refusals = dict(row["refusals"])
    steering = dict(row.get("steeringRefusals", []))
    clock_at = row["log"].index(["grant", clock, 0])
    for i, event in enumerate(row["log"]):
        if i in standard_refusals or i in steering:
            u = source if i in standard_refusals else steering[i]
            assert stocks[u] <= 1 and event == ["grant", u, len(groups[u])]
            if i in standard_refusals:
                assert standard_refusals[i] == len(groups[u])
        if event[0] == "grant":
            _, u, t = event
            assert len(groups[u]) == t
            stocks[u] += 1
        else:
            _, u, v, side, incoming = event
            assert stocks[u] > 1 and hands.get(u, 0) == side
            assert charts[str(u)][0][side] == v and charts[str(v)][1][incoming-3] == u
            hands[u] = (side+1) % 3
            stocks[u] -= 1
            stocks[v] += 1
            groups[u].append(side)
            groups[v].append(incoming)
    assert {str(u): bytes(words).hex() for u, words in groups.items() if words} == row["books"]
    science = [(e[1], e[2]) for e in row["log"][:clock_at] if e[0] == "paid"]
    circuit = list(zip(track, track[1:]+[source]))
    expected = {"circuit": circuit, "stopped": circuit[:1], "no_launch": [],
                "last_payer": [circuit[0], circuit[-1]]}
    if mode == "dated_substitute":
        assert science[0] == circuit[0] and science[-1] == circuit[-1]
        assert set(circuit) - set(science)
        if last == 0:
            assert science == [circuit[0], *circuit[-2:]]
        else:
            assert first == 0
            detour = row["detour"]
            assert detour[0] == 0 and detour[-2:] == [last, source]
            assert set(detour[1:-2]).isdisjoint(track)
            assert set(zip(detour, detour[1:])) <= set(science)
    else:
        assert science == expected[mode]
    successful = mode in ("circuit", "last_payer", "dated_substitute")
    assert row["log"][clock_at+1][0:3] == ["paid", clock, source]
    price = []
    bill = 0
    destinations = []
    for entry in row["log"][clock_at+2:]:
        if entry[0] == "grant":
            assert entry[1] == source
            bill += 1
        else:
            assert entry[1] == source
            price.append(bill)
            destinations.append(entry[2])
            bill = 0
    assert set(destinations) == set(charts[str(source)][0])
    assert price == row["prices"] == ([0, 0, 1] if successful else [0, 1, 1])
    assert len(standard_refusals) == sum(price) and bill == 0
    book = row["sourceBook"]
    cut = row["sourceCut"]
    assert book[:len(cut)] == cut and book[0]["owner"] == [str(source//2), source%2]
    reads = [e for e in book if e["kind"] == "credit"]
    assert [e["peer"] for e in reads] == [[str(v//2), v%2] for v in ([last, clock] if successful else [clock])]
    assert [e["clock"]["credit"] for e in reads] == ([1, 2] if successful else [1])
    return source


def check():
    data = load(HERE / "books.json.gz")
    extras = load(HERE / "dated.json.gz")
    matches, restored = 0, 0
    for level in ("1", "2"):
        survey = load(HERE.parent / f"level{level}.json.gz")
        charts = survey["charts"]
        canonical = {tuple(p["vertices"]): parent_route(p, charts)
                     for p in survey["panels"] if p["kind"] == "pair"}
        seen = set()
        for case in data[level]:
            corners, sense, lane = tuple(case["corners"]), case["sense"], case["lane"]
            key = corners, sense, lane
            assert key not in seen
            seen.add(key)
            original = canonical[corners]
            at = case["rotation"]
            assert at == (1 if corners == (0, 1) else 0)
            rotated = original[at:]+original[:at]
            assert case["route"] == (rotated if sense == 1 else [rotated[0], *rotated[:0:-1]])
            arms = case["runs"]
            assert set(arms) == {"circuit", "last_payer", "stopped", "no_launch"}
            for mode, row in arms.items():
                source = inspect(row, mode, case, charts)
            real, fake = arms["circuit"], arms["last_payer"]
            assert real["books"][str(source)] == fake["books"][str(source)]
            assert real["refusals"][0][1] == fake["refusals"][0][1]
            assert [r["kind"] for r in real["witnessCut"]] == ["opening", "credit", "debit"]
            assert [r["kind"] for r in fake["witnessCut"]] == ["opening", "credit"]
            if real["sourceBook"] == fake["sourceBook"]:
                matches += 1
                assert not (corners == (0, 1) and lane == 1)
            else:
                assert corners == (0, 1) and lane == 1 and source == 7
                for x, y in zip(real["sourceBook"], fake["sourceBook"], strict=True):
                    if x != y:
                        assert x["kind"] == "credit"
                        assert (x["latestForeignCredit"], y["latestForeignCredit"]) == (1, 0)
                        assert x == {**y, "latestForeignCredit": 1}
                extended, = [c for c in extras[level] if c["sense"] == sense]
                assert all(extended[k] == case[k] for k in case if k != "runs")
                correction = extended["runs"]["dated_substitute"]
                inspect(correction, "dated_substitute", extended, charts)
                assert correction["sourceBook"] == real["sourceBook"]
                assert correction["refusals"][0][1] == real["refusals"][0][1]
                restored += 1
        assert len(seen) == 24 and len(extras[level]) == 2
    assert (matches, restored) == (44, 4)
    return matches, restored


if __name__ == "__main__":
    assert __debug__
    matched, dated = check()
    replay = json.loads((HERE / "replay.json").read_text())
    assert replay["id"] == "pair-return-work" and replay["rows"] == ["OW-01"]
    values = [[item["value"] for item in frame["values"]] for frame in replay["frames"]]
    assert values == [["0, 0, 1", "0, 1, 1"], [str(matched+dated), str(matched)],
                      ["1", "0"], [str(dated), "6"]]
    assert all((HERE / frame["evidence"]).is_file() for frame in replay["frames"])
    print("Complete matching receiver books, direct and separately dated controls:", matched, dated)
