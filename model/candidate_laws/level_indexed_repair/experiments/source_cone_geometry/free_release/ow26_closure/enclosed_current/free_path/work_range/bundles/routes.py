"""Select receiving stations from earlier blank books and frozen route forecasts."""

from collections import deque
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FREE = HERE.parents[1]
OLD = run_path(str(FREE / "read.py"))
load = OLD["load"]


def geometry():
    return load(HERE.parent / "limit/witness.json.gz")


def doors_and_depth(panel):
    names = panel["names"] + [panel["sink"]]
    doors = {
        u: [names[j] for j in row]
        for u, row in zip(panel["names"], panel["near"], strict=True)
    }
    depth = {0: 0}
    q = deque(depth)
    while q:
        u = q.popleft()
        for v in doors[u]:
            if v in doors and v not in depth:
                depth[v] = depth[u] + 1
                q.append(v)
    return doors, depth


def pairs(data, held=False):
    train = load(FREE / "training.json.gz")
    forecast = load(FREE / "forecasts.json.gz")
    raw = load(FREE / "held.json.gz") if held else None
    by_level = {level: doors_and_depth(p) for level, p in data["levels"].items()}
    offices = load(FREE.parent / "books.json.gz")
    previous = load(FREE.parent / "projected/neighbours.json.gz")
    result = {}
    for key, setup in train.items():
        level = key.split("/")[0]
        doors, depth = by_level[level]
        sink = data["levels"][level]["sink"]
        roster = {int(h): v for h, v in setup["roster"].items()}
        assert all(doors[u] == row[0] for u, row in roster.items())
        flights = {}
        for label, (blank_book, _) in setup["trials"].items():
            s, q, p = map(int, label.split("/"))
            blank = OLD["recorded_route"](p, blank_book, roster, sink)[0]
            new = forecast[key][label]["source_only_and_reverse"]
            if raw is not None:
                rec = OLD["recorded_route"](p, raw[key][label], roster, sink)[0]
                assert rec == new
            flights.setdefault((s, q), {})[p] = (blank, new)
        for (s, q), paths in flights.items():
            # This is the matched source-only copy, independent of the later free paths.
            recorded = OLD["P"]["source_pages"](offices[key], previous[key], s, q)
            source, _ = OLD["P"]["tickets"](recorded, roster, sink)
            for cutoff in (2, 3, 4, 5):
                assert depth[s] < cutoff
                net = sum(
                    n * (int(depth.get(v, 10**9) >= cutoff) - int(depth[u] >= cutoff))
                    for (u, v), n in source.items()
                )
                assert net == q
            for p, r in combinations(sorted(paths), 2):
                sets = list(zip(paths[p], paths[r], strict=True))
                stages = {
                    "launch": [],
                    "first": [],
                    "through": [],
                    "shell": [],
                    "last": [],
                }
                through_live = True
                final_eq_shell = []
                collector = False
                for a, b in sets:
                    assert a[0] == p and b[0] == r
                    shell = tuple(
                        next((v for v in path[1:] if depth.get(v) == 6), None)
                        for path in (a, b)
                    )
                    i5 = tuple(
                        next(
                            (
                                j
                                for j, v in enumerate(path)
                                if j > 0 and depth.get(v) == 5
                            ),
                            None,
                        )
                        for path in (a, b)
                    )
                    through_live &= all(
                        j is not None and j < len(path) - 1 and depth[path[0]] < 5
                        for j, path in zip(i5, (a, b), strict=True)
                    )
                    stages["through"].append(
                        (a[i5[0]], b[i5[1]]) if None not in i5 else None
                    )
                    end = (a[-1], b[-1])
                    collector |= sink in end
                    stages["launch"].append((p, r))
                    stages["first"].append((a[1], b[1]))
                    stages["shell"].append(shell if None not in shell else None)
                    stages["last"].append(end if sink not in end else None)
                    final_eq_shell.append(
                        tuple(v == z for v, z in zip(end, shell, strict=True))
                    )
                result[key, s, q, p, r] = {
                    "near": r in doors[p],
                    "stages": stages,
                    "collector": collector,
                    "through_live": through_live,
                    "shell_at_end": final_eq_shell,
                    "launch_fixed": stages["first"][0] == stages["first"][1],
                }
    assert len(result) == 288 and sum(x["near"] for x in result.values()) == 96
    return result


def needed(rows, level):
    return sorted(
        {k[1] for k in rows if k[0].split("/")[0] == level}
        | {
            v
            for k, r in rows.items()
            if k[0].split("/")[0] == level
            for measures in r["stages"].values()
            for pair in measures
            if pair
            for v in pair
        }
    )
