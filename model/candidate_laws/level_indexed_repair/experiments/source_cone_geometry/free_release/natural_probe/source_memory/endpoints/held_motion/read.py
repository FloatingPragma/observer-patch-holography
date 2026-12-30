"""Check every trajectory against the separate source measurement and beginning clock."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
INVERSE = run_path(str(HERE.parent / "amounts.py"))
R = INVERSE["R"]
LAB = R["LAB"]
load = R["load"]


def inspect(row, bank, q, chart, sink, target, depth, doors, retained, old_source):
    # Each recorded source receipt advances that particular local clock by one.
    prior = sum(b % 8 >= 3 for b in bytes.fromhex(old_source.get(str(q), "")))
    start = bank["startCredit"]
    assert start == row["opening"][str(q)][1] + prior
    path, end = LAB["flight"](bank["words"], q, chart, sink)
    assert path
    positions = dict(doors)
    for u, k, v in path:
        assert k == positions[u]
        positions[u] = (k + 1) % 3
        assert u != target or retained
    assert end == (
        sink if retained else (target if any(v == target for _, _, v in path) else sink)
    )
    first = path[0][2]
    first_depth = depth.get(first)
    excursion = []
    for u, k, v in path:
        excursion.append(v)
        if v == q:
            break
    page = bytes.fromhex(bank["words"][str(q)])
    returned = excursion[-1] == q
    assert returned == any(b % 8 >= 3 for b in page)
    closest = None
    if returned:
        assert page[0] % 8 < 3 and page[1] % 8 >= 3
        closest = min(depth[v] for v in [q, *excursion])
    return first_depth, closest, len(excursion), start, tuple(path), end


def compare(level):
    row = load(HERE.parents[1] / "late.json.gz")[level]
    amounts = load(HERE.parent / "amounts.json.gz")[level]
    native = load(HERE / "books.json.gz")[level]
    chart = {int(h): v for h, v in row["chart"].items()}
    sink, target = row["sink"], row["target"]
    depth = LAB["distances"](chart, [target])
    depth.pop(sink)
    edges, weights = R["constants"](
        chart, sink, load(HERE.parent / "scores.json.gz")[level]
    )
    selections = []
    callers = row["standardSources"][:2]
    for k in (2, 4, 6):
        shell = [h for h in chart if h not in callers and depth[h] == k]
        selections.extend((min(shell), max(shell)))
    assert native["launchers"] == selections
    measured = {}
    for b in amounts["trials"]:
        before, after = [LAB["survey"](t, chart, sink) for t in b["surveys"]]
        signature = R["survey_score"](edges, weights, before, after, ())
        (reading,) = INVERSE["hypotheses"](signature, chart, weights, 3)
        assert reading == INVERSE["truth"](
            b["clearance"], b["caller"], b["count"], target, chart, sink
        )
        n, caller, deposit, lost = reading
        assert len(lost) + (deposit is not None) == n
        case = native["records"][f"{b['caller']}/{n}"]
        assert set(map(int, case)) == set(selections)
        measured[b["caller"], n] = {
            q: inspect(
                row,
                case[str(q)],
                q,
                chart,
                sink,
                target,
                depth,
                after,
                deposit is not None,
                b["clearance"],
            )
            for q in selections
        }
    print("Level", level, "target", target, "launchers", selections)
    for caller in callers:
        for q in selections:
            series = [measured[caller, n][q] for n in range(4)]
            print(
                "caller",
                caller,
                "launcher",
                q,
                "depth",
                depth[q],
                "first",
                [s[0] for s in series],
                "closest on first return",
                [s[1] for s in series],
                "tickets",
                [s[2] for s in series],
                "clock",
                [s[3] for s in series],
            )
    if level == "1":
        q0 = row["source"]
        ctrl = load(HERE.parent / "controls.json.gz")[level]["runs"]["56"]
        (before, after) = [LAB["survey"](r, chart, sink) for r in ctrl["surveys"]]
        (ident,) = R["matching_pairs"](
            chart, weights, [R["survey_score"](edges, weights, before, after, ())]
        )
        assert ident == (q0, target)
        starts = {
            h: ctrl["prelude"].get(h, "") + ctrl["flight"].get(h, "")
            for h in set(ctrl["prelude"]) | set(ctrl["flight"])
        }
        alternate = {}
        for q in selections:
            v = inspect(
                row,
                native["control"][str(q)],
                q,
                chart,
                sink,
                target,
                depth,
                after,
                True,
                starts,
            )
            alternate[q] = v
            orig = measured[q0, 1][q]
            print(
                "623/147",
                q,
                "first",
                orig[0],
                v[0],
                "closest",
                orig[1],
                v[1],
                "tickets",
                orig[2],
                v[2],
                "clock",
                orig[3],
                v[3],
                "identical flight",
                orig[4] == v[4],
            )
        assert (measured[q0, 1][51][:2], alternate[51][:2]) == ((5, None), (3, 3))
        assert (measured[q0, 1][11][:2], alternate[11][:2]) == ((5, 4), (7, None))
        assert measured[q0, 1][153][4] == alternate[153][4]
    if level == "2":
        for caller in callers:
            assert [
                (measured[caller, n][440][0], measured[caller, n][258][0])
                for n in (0, 1)
            ] == [(3, 3), (1, 5)]
        assert [measured[26, n][78][1:4] for n in (1, 2, 3)] == [
            (4, 756, 2111),
            (6, 8, 2111),
            (6, 8, 2111),
        ]
        assert measured[268, 2][78][1:4] == (None, 1714, 2111)
    return measured


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in ("1", "2"):
        compare(level)
