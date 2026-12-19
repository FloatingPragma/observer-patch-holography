"""Follow identities all the way between trips, including intervening holds at 0."""

from collections import Counter, defaultdict
from hashlib import sha256
import json

from . import radial
from .survey import HERE, SEEDS, load


def chains(parent, trips):
    # Use each trip's start as the permanent name of a new lineage.
    roots = {}
    for trip in trips:
        start = trip["start"]
        t, home = start, 0
        while t > 1:
            home = int(parent[t - 1, home])
            t -= 1
            if home == -1:
                break
            if home == 0 and t in roots:
                roots[start] = roots[t]
                break
        roots.setdefault(start, start)
    return roots


def run():
    raw = (HERE / "radial.json").read_bytes()
    base = json.loads(raw)["histories"]
    results = {}
    for key in SEEDS:
        parent, _, trips = load(key)
        roots = chains(parent, trips)
        counts = Counter(roots.values())
        groups = defaultdict(list)
        for dest, entry in base[key]["entries"].items():
            for row in entry:
                groups[dest, roots[row[1]]].append(row)
        repeats = [v for v in groups.values() if len(v) > 1]
        changes = [radial.order(v) for v in repeats]
        results[key] = dict(
            roots=[roots[t["start"]] for t in trips],
            trips_per_carrier=sorted(counts.values(), reverse=True),
            repeated_pairs=len(repeats),
            distinct_destinations=len(
                {k for (k, _), v in groups.items() if len(v) > 1}
            ),
            consecutive=[sum(r[i] for r in changes) for i in range(4)],
        )
    return dict(radial=sha256(raw).hexdigest(), histories=results)


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
