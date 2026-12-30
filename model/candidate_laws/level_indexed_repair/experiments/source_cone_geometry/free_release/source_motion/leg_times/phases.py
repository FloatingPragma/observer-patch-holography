"""Identify matching local receipt and issue phases across restored copies of one mount."""

from collections import defaultdict
from fractions import Fraction as F
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
P = R["PREFIX"]


def joined(panel, cuts, arm, h):
    run = panel["trials"][arm]
    trial = run["continuation"][h]
    stations = trial["stations"]
    motors = trial["motors"]
    parents = defaultdict(set)
    dates = defaultdict(list)
    chart = panel["roster"]
    labels = []
    for label, shot in trial["shots"].items():
        if label in R["LABELS"] and R["cut_book"](
            cuts[arm][h][label], panel["sources"], run
        ) != ([], True):
            continue
        labels.append(label)
        _, (top, pr, anch), _ = R["graph"](shot, chart, stations, motors, label)
        rows = [{"words": shot["words"]}]
        site, pairs, _ = P["streams"](rows, chart, tuple(stations[:2]))
        at = defaultdict(int)
        key = {}
        for n, (s, ticket, receive, _) in site.items():
            at[s] += 1
            if s in stations:
                # Every fork copies the same entire prior journal. Include all
                # new local words (including the current event), not just receipts.
                key[n] = (
                    s,
                    run["formation"].get(str(s), ""),
                    shot["words"][str(s)][: 2 * at[s]],
                )
            else:
                key[n] = (label, n)
        for n in top:
            parents[key[n]].update(key[u] for u in pr[n])
            if n in anch:
                dates[key[n]].append(anch[n])
    topo = list(TopologicalSorter(parents).static_order())
    fixed = {u: events[0] for u, events in dates.items()}

    def minus(a, b):
        return tuple(x - y for x, y in zip(a, b, strict=True))

    equal = {
        minus(f, group[0])
        for group in dates.values()
        for f in group[1:]
        if f != group[0]
    }
    before = {}
    seen = {R["form"](v3=1), R["form"](v4=1)}
    for u in topo:
        earlier = set()
        for p in parents[u]:
            earlier.update(before[p])
            if p in fixed:
                earlier.add(p)
        before[u] = earlier
        if u in fixed:
            seen.update(minus(fixed[u], fixed[p]) for p in earlier)
    return seen, equal, (topo, parents, fixed), labels


def tag_matches(panel, arm, h):
    run = panel["trials"][arm]
    case = run["continuation"][h]
    stations = case["stations"]
    ref = {}
    for label in ("flight", *R["LABELS"]):
        shot = case["shots"][label]
        frames = [{"words": shot["words"]}]
        site, paid, _ = P["streams"](frames, panel["roster"], tuple(stations[:2]))
        local = defaultdict(int)
        names = {}
        for node, (v, _, _, _) in site.items():
            local[v] += 1
            names[node] = (
                run["formation"].get(str(v), ""),
                shot["words"][str(v)][: 2 * local[v]],
            )
        nominated = (
            set()
            if label == "flight"
            else R["PULSE"]["echo_tickets"](
                frames, panel["roster"], tuple(stations["XYZ".index(s)] for s in label)
            )
        )
        for j, (u, v) in enumerate(zip(stations, stations[1:])):
            key = (0, u, v, 1)
            if key not in paid:
                continue
            for which in ("send", "receive"):
                prefix = names[paid[key][which][0]]
                if label == "flight":
                    ref[j, which] = [prefix, []]
                elif ref[j, which][0] == prefix and key in nominated:
                    ref[j, which][1].append(label)
    return {key: labels for key, (_, labels) in ref.items()}


def stronger(arm, variant):
    # Same origins, periods, and reciprocal times on both assignments and controls.
    chart = "11/64 -59/64 1/8 1/8"
    if arm == "C3":
        if variant:
            times = "97/32 101/32 109/32"
            radar = "101/32 69/16 219/64 133/32 109/32 83/16 51/16 213/64"
        else:
            times = "97/32 101/32 53/16"
            radar = "101/32 69/16 213/64 265/64 53/16 83/16 51/16 213/64"
    else:
        times = "193/64 201/64 217/64"
        radar = "201/64 385/64 257/64 133/32 217/64 85/16 71/32 53/16"
    return tuple(map(F, ("1 " + chart + " " + times + " " + radar).split()))


def verify(panel, cuts, original, arm, h):
    forms, equal, (topo, parents, anchored), labels = joined(panel, cuts, arm, h)
    matches = tag_matches(panel, arm, h)
    primary = int(h) != 12
    assert matches == {
        (0, "send"): ["XY"],
        (0, "receive"): ["XY"],
        (1, "send"): [],
        (1, "receive"): ["YZ"] if primary else [],
    }
    if not primary:
        assert not equal and set(labels) == {"idle", "flight"}
        # The independently checked standalone assignments already date every
        # single shot. Check their simultaneous extension after gluing, too.
        models = [R["witness"](12, arm, v) for v in range(1 + (arm != "C3"))]
    else:
        assert len(equal) == 3 and set(labels) == set(R["LABELS"]) | {"idle", "flight"}
        models = [stronger(arm, v) for v in range(1 + (arm == "C3"))]
    for model in models:

        def dot(f):
            return sum(a * b for a, b in zip(f, model, strict=True))

        assert all(dot(f) > 0 for f in forms) and all(dot(f) == 0 for f in equal)
        P["R"]["extend_dates"](topo, parents, {u: dot(f) for u, f in anchored.items()})
        if primary:
            initial = model[6] - model[5]
            assert initial == model[3] == F(1, 8)
            ratio = (model[7] - model[6]) / initial
            assert ratio in (F(5, 4), 2)
            _, buyers = R["M"]["compare"](original)
            work = run_path(str(R["M"]["SOURCE"].parents[1] / "read.py"))[
                "calibration"
            ](original["survey"], buyers, original["roster"])[96]
            squares = [
                work[v, panel["sources"][1]]
                for v in panel["trials"][arm]["continuation"][h]["stations"]
            ]
            sign = R["work_sign"](squares, (initial, model[7] - model[6]))
            assert sign == (-1 if arm == "C3" and ratio == F(5, 4) else 1)
            print(
                arm,
                "first duration",
                initial,
                "second/first",
                ratio,
                "radial velocity change",
                sign,
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    panels = R["M"]["load"](HERE / "books.json.gz")
    cuts = R["M"]["load"](HERE / "cuts.json.gz")
    original = R["M"]["load"](HERE.parent / "books.json.gz")
    for width, panel in panels.items():
        for arm, trial in panel["trials"].items():
            for h in trial["continuation"]:
                verify(panel, cuts[width], original[width], arm, h)
    print(
        "Full matching-prefix dates verified across flight and all qualifying probes."
    )
