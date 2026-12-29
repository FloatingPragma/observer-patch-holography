"""Bound common directed passages carrying the full two signed inventories."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
RETURN = runpy.run_path(str(HERE.parent / "read.py"))
CAL = RETURN["PRIOR"]


def distances(sites):
    geometry = runpy.run_path(str(CAL["CHARGE"].parent / "levels.py"))
    result = []
    for u in sites:
        seen = {u: 0}
        frontier = {u}
        while not set(sites) <= seen.keys():
            following = {
                geometry["door"](202, v, side)[0] for v in frontier for side in range(3)
            } - seen.keys()
            frontier = {v for v in following if not geometry["drains"](202, v)}
            assert frontier
            distance = max(seen.values()) + 1
            seen.update(dict.fromkeys(frontier, distance))
        result.append([seen[v] for v in sites])
    return result


def radii(path, gains, distance):
    changes = [0] * 12
    changes[path[0]] = gains[path[0]]
    result = [0]
    for u, v in zip(path, path[1:]):
        changes[u] -= gains[v]
        changes[v] += gains[v]
        result.append(max(distance[v][j] for j, value in enumerate(changes) if value))
    return result


def main():
    data = CAL["load"](CAL["CHARGE"] / "buried_target/books.json.gz")
    sites = data["ring"] + data["rim"]
    gains = [3 * q for q in RETURN["effective_meter"](sites)]
    distance = distances(sites)
    doors, slots = zip(
        *(
            [
                [sites.index(v) if v in sites else None for v in row]
                for row in data["charts"][str(u)]
            ]
            for u in sites
        ),
        strict=True,
    )
    lengths = Counter()
    independent = Counter()
    for idx, opening in enumerate(CAL["RING_READER"]["OPENINGS"]):
        paths = [
            CAL["RING_READER"]["decode"](
                data["cases"][f"-1/{i}"][idx], -1, i, opening, doors, slots
            )
            for i in range(6)
        ]
        sizes = [radii(p, gains, distance) for p in paths]
        for i in range(3):
            for j in range(3, 6):
                for a, u in enumerate(paths[i]):
                    for b, v in enumerate(paths[j]):
                        if u != v or sizes[i][a] > 1 or sizes[j][b] > 1:
                            continue
                        detached = min(distance[u][i], distance[u][j]) > 1
                        for k, (x, y) in enumerate(
                            zip(paths[i][a + 1 :], paths[j][b + 1 :]), 1
                        ):
                            if x != y or max(sizes[i][a + k], sizes[j][b + k]) > 1:
                                break
                            detached &= min(distance[x][i], distance[x][j]) > 1
                            lengths[k] += 1
                            if detached:
                                independent[k] += 1
    print(
        "Ranked by consecutive common payments with radius-one support:", dict(lengths)
    )
    print("Both launch sites outside every such neighbourhood:", dict(independent))
    assert set(lengths) == set(independent) == {1}
    return lengths, independent


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
