"""Check native source bids, every recorded flight and the repeated held incidence."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
CLOCK = run_path(str(HERE.parents[4] / "source_ray/receiver_sky/later/clock_read.py"))
load = BASE["load"]
M = BASE["M"]


def bid(row, sites, chart):
    return [M["bid"](h, b, chart) for h, b in zip(sites, row, strict=True)]


def aperture(shots, p, y, chart, sites, opening):
    destinations = []
    for shot in shots:
        assert bid(shot["bids"], sites, chart) == opening
        words = shot["words"]
        events, pairs, _ = CLOCK["books"]({h: "" for h in words}, words, chart)
        assert len(pairs) == 4
        assert sorted(v[0] for u, v in pairs.items() if u[0] == p) == sorted(
            chart[str(p)]["doors"]
        )
        (receipt,) = [v for u, v in pairs.items() if u[0] == p and v[0] == y]
        ((issued, target),) = [(u, v) for u, v in pairs.items() if u[0] == y]
        assert (
            receipt[1] < issued[1]
            and events[issued] // 8 & (events[receipt] // 8) == events[receipt] // 8
        )
        destinations.append(target[0])
    assert len(destinations) == 12
    for step in range(0, 12, 3):
        assert destinations[step : step + 3] == destinations[:3]
        assert set(destinations[step : step + 3]) == set(chart[str(y)]["doors"])
    return destinations


def summarize(parts, h, start_path, chart, sites, opening, protected):
    p, y, f = start_path[-3:]
    counts = Counter()
    totals = Counter()
    profile = []
    first_change = None
    first_source = None
    for i, row in enumerate(parts, 1):
        path = M["flight"](h, row["words"], chart, row["loss"])
        if i == 1:
            assert path[: len(start_path)] == start_path
        pairs = list(zip(path, path[1:]))
        if any(k in sites for k in path) and first_source is None:
            first_source = i
        closing = bid(row["bids"], sites, chart)
        if closing != opening and first_change is None:
            first_change = i
        if protected:
            assert closing == opening
            assert [j for j in path if j in sites] == (
                [] if row["caught"] is None else [path[-1]]
            )
            assert row["caught"] is None or row["caught"] == path[-1]
        for (u, v), (v2, z) in zip(pairs, pairs[1:]):
            assert v == v2
            if v == y:
                totals[z] += 1
                if u == p:
                    counts[z] += 1
        if i % 24 == 0 or i == len(parts):
            profile.append(
                (
                    i,
                    counts[p],
                    sum(counts.values()),
                    sum(totals.values()),
                    sum(r["caught"] is not None for r in parts[:i]) if protected else 0,
                )
            )
        # Every science exit advances the native cyclic door, independent of the incidence.
        assert (
            max(totals.values(), default=0)
            - min((totals[v] for v in chart[str(y)]["doors"]), default=0)
            <= 1
        )
    return profile, first_source, first_change


def verify(width, primary, absorbed, held, old):
    chart = held["roster"]
    c = primary["ring"][0]
    sites = (25, c)
    result = {}
    for mode, arms in primary["trials"].items():
        exits = {}
        for arm, source in arms.items():
            original = old["trials"][mode]["sources"][arm]["exposures"]["source mark"]
            assert source["pulse"] == original["source_word"]
            opening = bid(source["bids"], sites, chart)
            assert [q[0] for q in opening] == [2, 2 - int(arm)]
            for h, shot in source["shots"].items():
                launch = int(h)
                path = BASE["RAY"]["path"](launch, original["beams"][h]["words"], chart)
                p, y = path[-3:-1]
                assert path[-1] == (
                    p
                    if mode == "ring" and arm == "1"
                    else chart[str(y)]["doors"][
                        (chart[str(y)]["doors"].index(p) - 1) % 3
                    ]
                )
                exits[arm, h] = aperture(shot["beam"], p, y, chart, sites, opening)
                assert exits[arm, h][0] == path[-1]
                free, paid, changed = summarize(
                    shot["train"], launch, path, chart, sites, opening, False
                )
                assert len(shot["train"]) == 24 and paid == changed
                kept = absorbed["trials"][mode][arm]["shots"][h]["train"]
                rest = held["trials"][mode][arm]["shots"][h]["train"]
                assert kept == rest[:96]
                full = rest
                assert len(kept) == 96
                assert len(full) == 192 or full[-1]["loss"] == 1
                assert all(r["loss"] == 0 for r in full[:-1])
                profile, _, change = summarize(
                    full, launch, path, chart, sites, opening, True
                )
                assert change is None
                result[mode, arm, launch % 10**6] = profile
                if width == "14":
                    print(
                        mode,
                        arm,
                        launch % 10**6,
                        "source bid first changed on unrestricted shot",
                        changed,
                        "preserved observations",
                        profile[3],
                        profile[-1],
                    )
        for h in arms["1"]["shots"]:
            offset = int(mode == "ring")
            assert exits["1", h] == (exits["0", h][offset:] + exits["0", h][:offset])
    return result


def main():
    pri, a, h, old = [
        load(f)
        for f in (
            HERE / "books.json.gz",
            HERE / "absorbed.json.gz",
            HERE / "held.json.gz",
            HERE.parent / "books.json.gz",
        )
    ]
    for box in (pri, a):
        assert box["14"]["trials"] == box["18"]["trials"]
    profiles = [verify(w, pri[w], a[w], h[w], old[w]) for w in ("14", "18")]
    for key, narrow in profiles[0].items():
        wide = profiles[1][key]
        assert narrow[:4] == wide[:4]
        # Some boundary stations renumber incoming slots before any science unit leaves.
        mode, arm, short = key
        names = h["14"]["trials"][mode][arm]["shots"]
        (name,) = (n for n in names if int(n) % 10**6 == short)
        left = names[name]["train"]
        right = h["18"]["trials"][mode][arm]["shots"][name]["train"]
        first = next((i for i, (a, b) in enumerate(zip(left, right)) if a != b), None)
        if first is not None:
            assert left[first]["loss"] == 1 or M["flight"](
                int(name), left[first]["words"], h["14"]["roster"], left[first]["loss"]
            ) == M["flight"](
                int(name),
                right[first]["words"],
                h["18"]["roster"],
                right[first]["loss"],
            )
        print(
            key,
            "common prefix",
            first if first is not None else min(len(left), len(right)),
            "narrow/wide last",
            narrow[-1],
            wide[-1],
        )
    wide = h["18"]
    touched = set()
    for group in wide["trials"].values():
        for source in group.values():
            for series in source["shots"].values():
                for packet in series["train"]:
                    assert packet["loss"] == 0
                    touched.update(packet["words"])
                    for bids in packet["bids"]:
                        for book in bids:
                            touched.update(book)
    assert all(
        None not in wide["roster"][j][k] for j in touched for k in ("doors", "incoming")
    )
    near = wide["trials"]["ring"]
    far = wide["ring"][2]
    first = None
    for index, packet in enumerate(near["0"]["shots"]["15"]["train"], 1):
        path = M["flight"](15, packet["words"], wide["roster"])
        if (12, far, 12) in zip(path, path[1:], path[2:]):
            first = index
            break
    assert first == 105
    expected = {
        15: ((7, 29), (5, 29)),
        8: ((2, 20), (2, 20)),
        788132: ((12, 53), (12, 53)),
    }
    for emitter, batches in expected.items():
        for arm, held in enumerate(batches):
            v = profiles[1]["ring", str(arm), emitter]
            assert tuple(v[-1][i] - v[3][i] for i in (1, 2)) == held
    print(
        len(touched),
        "fully enrolled homes on wide free paths and bid books; first backtrack on the vacant 15 train",
        first,
    )
    return profiles[1]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
