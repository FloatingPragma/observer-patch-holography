"""Compare the entire fresh optical-head probe and the signed target's own words."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
experiment = run_path(str(HERE / "program.py"))
q = experiment["parent"]
r = q["r"]
prior = r["past"]
load = r["load"]
X = prior["X"]
SIGNED_TARGET = 32676884
F = 32676979
P = 32676891
Y = 32674332


def trace(cut, books):
    """A single surplus has exactly one next payer until a vacancy or a collector."""
    u = X
    holdings, h, _ = cut
    h = h.copy()
    stations = [u]
    while u in holdings:
        door = h.get(u, 0)
        h[u] = (door + 1) % 3
        u = r["chart"](u)[door]
        stations.append(u)
        assert len(stations) <= 1 + sum(len(v) // 2 for v in books.values())
    return stations


def bare_key(k):
    return "0/" + k


def check_short(mode, rows, opening, comparison):
    assert rows.keys() == experiment["programs"].keys() and len(rows) == 40
    reverse = mode == "opposite"
    initial = prior["start"](mode, opening["launch"])
    cuts = {}
    outputs = {}
    for k, funds in experiment["programs"].items():
        old, probe = rows[k]
        for previous, previous_funds in q["programs"].items():
            if funds == previous_funds:
                assert [old, probe] == comparison[previous][::2]
        cut, _, _ = prior["replay"](initial, funds, old, reverse)
        prior["replay"](cut, {X: 1}, probe, reverse)
        path = trace(cut, probe)
        cuts[k] = cut
        outputs[k] = tuple(path)
        if k.startswith("3/") and k.split("/")[1] in ("W", "T", "TT", "LR", "blank"):
            assert SIGNED_TARGET in cut[0] and cut[1][SIGNED_TARGET] == 2
            long = k.split("/")[1] in ("T", "TT")
            assert (P in cut[0]) == long
            assert F not in cut[0]
            assert sum(v == SIGNED_TARGET for v in path) == 2 * long
            assert len(bytes.fromhex(probe.get(str(SIGNED_TARGET), ""))) == 4 * long
            assert path[-1] == (F if long else P)
    partitions = (
        ("blank W R", "B U D L T TT LR"),
        ("blank W R B U D L T TT LR",),
        ("blank W R B U L T TT LR", "D"),
        ("blank W R L LR", "B U D T TT"),
    )
    for n, classes in enumerate(partitions):
        actual = defaultdict(set)
        for inp in experiment["inputs"]:
            words = rows[f"{n}/{inp}"][1]
            actual[tuple(sorted(words.items()))].add(inp)
        assert {frozenset(g) for g in actual.values()} == {
            frozenset(g.split()) for g in classes
        }
    if mode == "pulse":
        assert outputs["0/W"] == (X, 32676866, X, 32676876, 32670739)
        assert outputs["3/W"] == outputs["0/T"] == (X, 32676894, P)
        assert outputs["3/T"] == (
            X,
            32676894,
            32676893,
            32676882,
            32676887,
            SIGNED_TARGET,
            P,
            SIGNED_TARGET,
            F,
        )
    return cuts


def compare_series(mode, trials, cuts, short):
    reverse = mode == "opposite"
    assert trials.keys() == {"B", "U", "D", "W", "T", "TT", "LR"}
    answers = {}
    for k, series in trials.items():
        cut = cuts[bare_key(k)]
        assert len(series) == 97 and series[0] == short[bare_key(k)][1]
        if k in ("B", "U", "D") and mode == "pulse":
            assert (
                sum(v >= 3 for v in bytes.fromhex(short[bare_key(k)][0][str(Y)])) == 2
            )
        credits = []
        for i, probe in enumerate(series, 1):
            if i == 3 and mode in ("local", "pulse") and k in ("B", "U", "D"):
                path = trace(cut, probe)
                assert path[2:4] == [
                    32676879,
                    32676876 if mode == "local" else 32676872,
                ]
            if i == 25 and mode == "pulse" and k in ("U", "B"):
                path = trace(cut, probe)
                assert path[56:58] == [32674321, 32674416 if k == "U" else 33360904]
            cut, _, _ = prior["replay"](cut, {X: 1}, probe, reverse)
            local = bytes.fromhex(probe.get(str(Y), ""))
            credits.extend(
                (i, prior["incoming"](Y, reverse)[v - 3]) for v in local if v >= 3
            )
        assert len(credits) >= 29
        answers[k] = credits[28]
    if mode == "pulse":
        visited = {
            int(u) for sequence in trials.values() for shot in sequence for u in shot
        }
        guide = prior["guide"]
        assert visited.intersection(guide) == set(guide[-12:])
        assert guide[-12] == 32676904
    live = mode != "local"
    expected = (
        [(94, 32674323), (95, 32674309), (94, 32674335)]
        if live
        else [(93, 32674309)] * 3
    )
    assert [answers[k] for k in ("B", "U", "D")] == expected
    assert answers["W"] == answers["T"] == ((97 if live else 96), 32674335)
    assert answers["TT"] == answers["LR"] == ((97 if live else 96), 32674309)
    if mode == "pulse":
        assert (
            trials["U"][:24] == trials["B"][:24] and trials["U"][24] != trials["B"][24]
        )
        assert trials["U"][0] == trials["D"][0] and trials["U"][1] != trials["D"][1]
    print(
        mode,
        "29th payer for B,U,D,W,T,TT,LR",
        [answers[k][1] for k in ("B", "U", "D", "W", "T", "TT", "LR")],
    )


def main():
    data = load(HERE / "books.json.gz")
    others = load(HERE.parent / "books.json.gz")
    shots = load(HERE.parents[1] / "parts.json.gz")
    repeats = load(HERE / "repeats.json.gz")
    assert (
        set(data)
        == set(others)
        == set(shots)
        == set(repeats)
        == {"empty", "pulse", "local", "opposite"}
    )
    for mode, rows in data.items():
        cuts = check_short(mode, rows, shots[mode], others[mode])
        compare_series(mode, repeats[mode], cuts, rows)
    print("160 single X probes and 2,716 subsequent release intervals read.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
