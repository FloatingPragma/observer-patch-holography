"""Verify matched preparation accounts, priced residents and blind free-flight forks."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
old = F["OLD"]
route = F["route"]


def numbered_issues(pages):
    return Counter((int(u), d) for u, tape in pages.items() for d in bytes.fromhex(tape) if d < 3)


def account(shots, offices, sink, empty):
    vacancies, versions, counts, exits = set(empty), {}, Counter(), Counter()
    for shot in shots:
        vacancies, versions, bins = old["receipt"](offices, sink, shot, vacancies, versions)
        counts.update(numbered_issues(shot[3]))
        exits.update(bins)
    return vacancies, versions, counts, exits


def bid(home, pages, offices, sink):
    walked = route(home, pages, offices, sink)
    assert len(walked) == 2


def verify():
    calibration = old["archive"]("calibration")
    stored = old["archive"]("held")
    predictions = json.loads((HERE / "forecast.json").read_text())
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(data) == {k for k, v in predictions.items() if "excluded" not in v}
    totals = Counter()
    records = []
    for key, record in data.items():
        level, seed, _ = key.split("/")
        panel = f"{level}/{seed}"
        p = calibration[panel]
        held = stored[panel]
        case = predictions[key]
        source, t = p["src"][0], case["matched_payer"]
        sink = p["sink"]
        offices = old["roster"](p)
        doors = {u: x[:2] for u, x in offices.items()}
        radii = F["FLIGHT"]["ranges"](source, {u: x[0] for u,x in offices.items()}, sink)
        oldkey = f'{case["payer"]}/{case["budget"]}'
        base, extra, _ = p[oldkey]
        paid = held[oldkey][0]
        opening = held["opening"][0]
        assert opening == [source, 1, 0, {}]
        # One more grant after the silent first grant buys an issue at S.
        assert sum(numbered_issues(held["controls"][0][3])[source, d] for d in range(3)) >= 1
        treatment = account([opening, paid], offices, sink, p["src"])
        control = account([base, record["suffix"]], offices, sink, p["src"])
        assert not control[0] and treatment[0] == control[0] and treatment[3] == control[3]
        ordered = route(source, extra[3], doors, sink)
        j = case["cut"]
        assert ordered[-1] == sink and route(t, record["suffix"][3], doors, sink) == ordered[j:]
        prefix = Counter(ordered[:j])
        excess = Counter()
        for u, v in zip(ordered[:j], ordered[1:j+1]):
            excess[u, doors[u][0].index(v)] += 1
        assert treatment[2] == control[2] + excess
        for arm in ("control", "source"):
            for u in (source,t):
                bid(u, record["prices"][arm][str(u)], doors, sink)
        assert set(record["flights"]) == {str(row[2]) for row in case["launches"]}
        for radius, fork, u, first, ctl, exp in case["launches"]:
            walks = []
            for arm, setup in (("control", control), ("source", treatment)):
                flight, after_bid = record["flights"][str(u)][arm]
                assert flight[0:2] == [u,1]
                end, _, _ = old["receipt"](offices, sink, flight, setup[0], setup[1])
                assert not end
                bid(source, after_bid, doors, sink)
                walk = route(u, flight[3], doors, sink)
                assert walk[:2] == [u, fork] and doors[u][0][first] == fork
                assert walk[2] == doors[fork][0][ctl if arm == "control" else exp]
                assert walk[-1] == sink
                walks.append(walk)
            blank, signal = walks
            split = next((i for i,x in enumerate(blank[:-1]) if prefix[x] % 3), None)
            if split is None:
                assert blank == signal
            else:
                v = blank[split]
                assert signal[:split+1] == blank[:split+1]
                # A terminal observer may have several numbered collector doors, so
                # decode issuing doors from actual local debit words on both arms.
                ports = []
                for arm in ("control", "source"):
                    page = record["flights"][str(u)][arm][0][3][str(v)]
                    events = [d for d in bytes.fromhex(page) if d < 3]
                    ports.append(events[blank[:split].count(v)])
                assert (ports[1] - ports[0]) % 3 == prefix[v] % 3
            no_sources = not ({source,t} & (set(blank) | set(signal)))
            no_centre = source not in blank and source not in signal
            totals["flights"] += 1
            totals["same_second"] += ctl == exp
            totals["changed_second"] += ctl != exp
            if ctl != exp:
                distance_change = radii[signal[2]] - radii[blank[2]]
                direction = "in" if distance_change < 0 else "out" if distance_change > 0 else "same"
                totals["fork_range_" + direction] += 1
            totals["later_fork"] += split is not None and split > 1
            totals["identical_routes"] += split is None
            totals["changed_second_avoid_both"] += ctl != exp and no_sources
            totals["changed_second_avoid_centre"] += ctl != exp and no_centre
            totals["any_fork_avoid_both"] += split is not None and no_sources
            records.append((int(level), seed, case["budget"], radius, fork, u, ctl, exp,
                            split, len(blank)-1, len(signal)-1, no_sources))
    print(json.dumps(totals, sort_keys=True))
    for level in (2,3,202):
        chosen = [x for x in records if x[0] == level and x[6] != x[7] and x[-1]]
        if chosen:
            print("Farthest source-avoiding fork at level", level, max(chosen, key=lambda x: x[3]))
    print("Matched second-step radii", sorted(set(r[3] for r in records)))
    return totals, records


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
