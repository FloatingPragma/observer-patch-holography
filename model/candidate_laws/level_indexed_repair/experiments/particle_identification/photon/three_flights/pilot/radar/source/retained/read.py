"""Blindly read the priced source and the terminal's dated direction."""

from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parents[1] / "read.py"))
load, lab = P["load"], P["LAB"]


def price(bids):
    passes = []
    for n, prep in enumerate(bids):
        log, _ = P["signed"](prep, False)
        issues = [
            (h, v) for h, page in log.items() for side, v, _ in page if side == "out"
        ]
        assert len(issues) <= 1 and all(h == 1603 for h, v in issues)
        passes.append(bool(issues))
    cost = passes.index(True)
    assert passes == [n >= cost for n in range(3)]
    return cost


def decode(raw, key, intercept):
    sector, sense, formation, k, muted = key.split("/")
    k, muted = int(k), int(muted)
    evidence = raw["formation"]
    prep, _ = P["signed"](evidence, False)
    source_cost = [price(b) for b in raw["bids"]]
    assert source_cost[0] == source_cost[1] and source_cost[0] in (1, 2)
    routed = bool(prep)
    ray = lab["targets"][f"s{sector}.{sense}"]
    if routed:
        struck = [v for s, v, t in prep[164] if s == "out"]
        assert struck in ([1603], [189])
        path = ray + [167, 164, struck[0]]
        LAB_path = {h: [(s, v) for s, v, _ in page] for h, page in prep.items()}
        lab["path"](LAB_path, path)
        assert (
            sum(s == "out" for page in prep.values() for s, _, _ in page)
            == len(path) - 1
        )
    for h, prefix in evidence.items():
        assert raw["books"][h].startswith(prefix)
    increment = {
        h: s[len(evidence.get(h, "")) :]
        for h, s in raw["books"].items()
        if s != evidence.get(h, "")
    }
    assert "1603" not in increment
    log, parents = P["signed"](increment, False)
    pc = log[160]
    # The 65th mark also appears when the returning pulse is intercepted.
    assert len(P["positions"](pc, "in", 167)) == 64 + int(routed and not muted)
    picks = P["positions"](pc, "out", 167)
    arrivals = [(i, v) for i, (s, v, t) in enumerate(pc) if s == "in" and v != 167]
    assert len(picks) == 1 - muted
    assert len(arrivals) == int(not muted and not intercept)
    if muted:
        assert 1940 not in log
        reading = None
    else:
        issue = picks[0]
        assert sorted(v for s, v, t in pc if s == "out" and t) == [167, 417, 1601]
        assert sum(i < issue for i in P["positions"](pc, "in", 167)) == k
        outbound = lab["CLOSING"][::-1]
        if intercept:
            assert log[1940] == [("in", 1947, 1)]
            route = outbound
            reading = None
        else:
            i, bearing = arrivals[0]
            duration = P["detector_date"](pc, i) - k
            reading = (bearing, duration)
            # The direct copy 160 pays into this last relay was insufficient:
            # the matched intercept arm retains that copy, but has no answer.
            arm = lab["BASE"] if bearing == 1601 else ray
            route = outbound + arm[1:]
            assert route[-2] == bearing
        # The enrolled pulse is the one sent to 167. Verify its onward path,
        # including each last relay's separately signed guide-side receipt.
        for j, (u, v) in enumerate(pairwise(route)):
            receipt = P["first_marked"](log[v], "in", u)
            assert parents[v, receipt] == (u, issue)
            if j < len(route) - 2:
                issue = P["first_marked"](log[v], "out", route[j + 2])
                assert receipt < issue
            elif not intercept:
                assert receipt == arrivals[0][0]
    # Reveal named formation and route only after obtaining both readouts.
    assert routed == (formation in ("routed", "diverted"))
    assert source_cost[0] == (1 if formation in ("direct", "routed") else 2)
    if reading is not None:
        alternative = {(2, 1): 23, (2, -1): 24, (4, -1): 26, (4, 1): 27}[
            int(sector), int(sense)
        ]
        assert reading == ((1601, 23) if routed else (417, alternative))
    return reading, source_cost[0], increment


def guide_forecast(archive, surveys):
    predicted = 0
    for sector, sense in ((2, 1), (2, -1), (4, 1), (4, -1)):
        arms = {}
        for name in ("vacant", "direct", "routed", "diverted"):
            key = f"{sector}/{sense}/{name}/2/0"
            row = surveys[key]
            assert row["formation"] == archive[key]["formation"]
            readings = []
            for bid in row["bid"]:
                roster, _ = P["signed"](bid, False)
                issues = [
                    v
                    for h, page in roster.items()
                    for side, v, _ in page
                    if side == "out" and h == 1940
                ]
                readings.append(issues)
            assert (
                readings[0] == []
                and len(readings[1]) == 1
                and readings[2] == readings[1]
            )
            arms[name] = readings[1][0]
        calibration = {}
        for name in ("vacant", "routed"):
            key = f"{sector}/{sense}/{name}/2/0"
            calibration[arms[name]] = decode(archive[key], key, False)[0]
        assert len(calibration) == 2
        for name in ("direct", "diverted"):
            for k in (2, 5):
                key = f"{sector}/{sense}/{name}/{k}/0"
                assert calibration[arms[name]] == decode(archive[key], key, False)[0]
                predicted += 1
    assert predicted == 16
    print(
        "Independently bid guide direction predicts the port and date in all 16 comparison returns"
    )


def free_flights(books, mounts):
    tracks = {}
    for key, row in books.items():
        sector, sense, formation, _, _ = key.split("/")
        before = row["formation"]
        assert before == mounts[key]["formation"] == row["0"]
        assert all(row["1"][h].startswith(prev) for h, prev in before.items())
        changes = {
            h: s[len(before.get(h, "")) :]
            for h, s in row["1"].items()
            if s != before.get(h, "")
        }
        logs, parents = P["signed"](changes, False)
        route = [1947]
        used = Counter()
        while used[route[-1]] < len(logs[route[-1]]):
            u = route[-1]
            index = used[u]
            side, v, tag = logs[u][index]
            assert side == "out" and tag == 0
            used[u] += 1
            j = used[v]
            assert logs[v][j] == ("in", u, 0) and parents[v, j] == (u, index)
            used[v] += 1
            route.append(v)
        assert sum(used.values()) == sum(map(len, logs.values()))
        entry = route.index(160)
        contact = route.index(1603)
        assert entry < contact and route[1] == 1940
        optical = decode(mounts[key], key, False)[0]
        assert route[entry - 1] == optical[0]
        if formation in ("routed", "diverted"):
            prefix = [1947] + lab["BASE"]
        else:
            prefix = [1947] + lab["targets"][f"s{sector}.{sense}"]
        assert route[: entry + 1] == prefix
        tracks[int(sector), int(sense), formation] = route
    for sector, sense in ((2, 1), (2, -1), (4, -1), (4, 1)):
        for empty, full in (("vacant", "direct"), ("diverted", "routed")):
            short = tracks[sector, sense, empty]
            long = tracks[sector, sense, full]
            assert short[-1] == 1603 and short.count(1603) == 1
            assert long[: len(short)] == short and len(long) > len(short)
            assert long[len(short)] in P["peers"](1603)
        print(
            "Free payments to clearance",
            sector,
            sense,
            {
                f: len(tracks[sector, sense, f]) - 1
                for f in ("vacant", "direct", "diverted", "routed")
            },
        )
    print(
        len(tracks),
        "complete free flights and silent controls; first difference at direct source contact",
    )


def main():
    for name in ("off_path", "intercept"):
        intercept = name == "intercept"
        archive = load(HERE / f"{name}.json.gz")
        assert len(archive) == (16 if intercept else 48)
        if not intercept:
            guide_forecast(archive, load(HERE / "guide.json.gz"))
            free_flights(load(HERE / "flight.json.gz"), archive)
        panels = {}
        for key, raw in archive.items():
            sector, sense, formation, k, muted = key.split("/")
            panels.setdefault((sector, sense, k, muted), {})[formation] = decode(
                raw, key, intercept
            )
        outcomes = Counter()
        for panel in panels.values():
            for a, b in (("vacant", "direct"), ("routed", "diverted")):
                assert panel[a][0] == panel[b][0] and panel[a][1] != panel[b][1]
                assert panel[a][2] == panel[b][2]  # full new journals
            outcomes.update(r[0] for r in panel.values())
        print(
            name,
            len(archive),
            "independent before/after assays and matched pulse-book checks:",
            outcomes,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
