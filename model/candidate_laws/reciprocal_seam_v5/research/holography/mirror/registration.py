"""Read enrolled appointments separately from the new detector experiments."""

import json
from itertools import permutations, product
from pathlib import Path

import numpy as np

from ..receivers import spheres, stream

HERE = Path(__file__).resolve().parent
CENTRE = (
    1597151115,
    1597151113,
    1597151118,
    1597151119,
    1597151117,
    1597151112,
    1597151114,
    1597150790,
)
# F-, near-, C, near+, F+, preparation auxiliaries -, +, spare detector -
USED = ((0, 1), (1, 2), (2, 3), (3, 4), (0, 5), (4, 6), (1, 7))


def validate(keys, get):
    assert len(set(keys)) == 8
    d = [get(keys[i], keys[j]) for i, j in USED]
    assert min(d) > 0
    a, b, c, e, f, g, h = d
    assert a < b < c < e and a < f and e < g and a < h
    return {"stations": list(keys), "priorities": d}


def level202():
    run = stream.read_verified("manifest.json", stream.PIN, stream.ROOT)
    key = "catalogue/central.json"
    h = run["files"][stream.SLICE + "/" + key]["sha256"]
    entries = stream.read_verified(key, h, stream.ROOT)
    d = {
        tuple(sorted(p["owners"])): p["depth"]
        for p in entries
        if p["kind"] != "abstain"
    }
    assert (CENTRE[2], CENTRE[3], CENTRE[1]) == (
        stream.PANEL[0],
        stream.PANEL[2],
        stream.PANEL[3],
    )
    return {
        "manifest_sha256": stream.PIN,
        "central_sha256": h,
        **validate(CENTRE, lambda i, j: d[tuple(sorted((i, j)))]),
    }


def find(graph):
    """All directed eight-site appointments with the stated local orders."""
    for c, at in enumerate(graph):
        for i, j in permutations(at, 2):
            if at[i] >= at[j]:
                continue
            for (f, k), g in product(
                permutations(set(graph[i]) - {c}, 2), set(graph[j]) - {c}
            ):
                if not (
                    graph[i][f] < at[i]
                    and graph[i][f] < graph[i][k]
                    and at[j] < graph[j][g]
                ):
                    continue
                for x, y in product(graph[f], graph[g]):
                    keys = f, i, c, j, g, x, y, k
                    if (
                        len(set(keys)) == 8
                        and graph[f][x] > graph[f][i]
                        and graph[g][y] > graph[g][j]
                    ):
                        yield validate(keys, lambda a, b: graph[a][b])


def census(root, level):
    index = stream.read_verified("campaign.json", spheres.INDEX, stream.RECEIPTS)
    lab = f"level{level}"
    pin = index["runs"][lab]["sha256"]
    run = stream.read_verified("manifest.json", pin, stream.RECEIPTS / lab)

    def read(name, dtype, cols):
        path = root / lab / "material" / name
        h = run["files"][lab + "/material/" + name]["sha256"]
        assert stream.digest(path) == h
        return np.fromfile(path, dtype=dtype).reshape(-1, cols)

    nb = read("neighbors.u32", "<u4", 3)
    rows = read("rows.u8", "u1", 48)
    assert len(rows) == len(nb) == 20 * 4**level
    graph = [
        {
            int(b): int.from_bytes(rows[i, 8 + 2 * k : 10 + 2 * k], "little")
            for k, b in enumerate(line)
            if rows[i, 4 + k] >> 4 < 3
        }
        for i, line in enumerate(nb)
    ]
    assert all(
        graph[j][i] == d > 0 for i, line in enumerate(graph) for j, d in line.items()
    )
    found = sorted(find(graph), key=lambda r: r["stations"])
    return {
        "level": level,
        "manifest_sha256": pin,
        "appointments": len(found),
        "centres": len({p["stations"][2] for p in found}),
        "first": found[0] if found else None,
    }


def register(root):
    return {"level202": level202(), "complete": [census(root, j) for j in range(1, 5)]}


if __name__ == "__main__":
    import sys

    result = register(Path(sys.argv[1]))
    (HERE / "sites.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result)
