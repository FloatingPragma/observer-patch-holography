"""Select a returned exterior probe from paid blank-door calibrations."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
WAKE = run_path(str(HERE.parents[1] / "read.py"))


def forecast():
    bench, depth = WAKE["inputs"]()
    data = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    a, b, c = data["homes"]
    sites = {u for u in bench if bench[u][0]} | {a}
    openings = {}
    for donor, panel in data["rows"].items():
        filled = sites.copy()
        used = {b: 1, c: 1}
        formation = WAKE["predict"](bench, filled, used, int(donor))
        source = formation[-1][1]
        report = WAKE["predict"](bench, filled, used, source)
        for key, start, path in (
            ("formation", int(donor), formation),
            ("reply", source, report),
        ):
            tickets = WAKE["FLIGHT"](start, panel["turned"][key], data["roster"], [])
            assert path == [(u, v) for u, v, _ in tickets]
        openings[int(donor)] = (source, filled, used)

    # Before equality can be scored, all donors' histories must stay in the
    # surveyed exterior and give the same caller a positive current return.
    choices = []
    for caller in sorted(h for h in depth if depth[h] >= 2):
        paths = {u: [] for u in openings}
        for donor, (_, base, counts) in openings.items():
            filled, used = base.copy(), counts.copy()
            for _ in range(12):
                try:
                    edges = WAKE["predict"](bench, filled, used, caller)
                except KeyError:
                    break
                if any(v not in bench or depth.get(v, 7) < 2 for _, v in edges):
                    break
                paths[donor].append(edges)
        for cut in range(min(map(len, paths.values()))):
            groups = {b: [], c: []}
            for donor, attempts in paths.items():
                hops = attempts[cut]
                incoming = next((u for u, v in hops if v == caller), None)
                if incoming is None:
                    break
                groups[openings[donor][0]].append((hops[0][1], incoming))
            else:
                # Best correct reports from the two doors, four donors per source.
                signatures = set(groups[b] + groups[c])
                score = sum(
                    max(groups[b].count(sig), groups[c].count(sig))
                    for sig in signatures
                )
                choices.append((-score, cut + 1, caller, groups))
    assert choices
    best = min(choices, key=lambda x: x[:3])
    return best, len(choices)


if __name__ == "__main__":
    (score, step, caller, groups), eligible = forecast()
    print(
        "Eligible returns",
        eligible,
        "correct",
        -score,
        "out of 8 on admission",
        step,
        "caller",
        caller,
    )
    for h, pairs in groups.items():
        print(str(h)[-6:], [(str(x)[-6:], str(y)[-6:]) for x, y in pairs])
