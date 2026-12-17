"""Check the ten archived addresses against v5 receiver and contact records."""

import json
from bisect import bisect_left
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

import numpy as np

from ... import dynamics as v5
from ...research.holography.receivers import assess, glue, stream
from ..echo import pilot
from ..row_04.panel import ranks
from ..world.frames import admit

HERE = Path(__file__).resolve().parent
PATH = (
    1557806147,
    1557806144,
    1557804672,
    1557804864,
    1557804352,
    1557806464,
    1557806848,
    1557806851,
    1557806850,
    1557806862,
)


def extract(folder=stream.DEFAULT.parent):
    assert sha256((folder / "manifest.json").read_bytes()).hexdigest() == stream.PIN
    keys = np.memmap(folder / "material/keys.u64", "<u8", "r")
    neighbors = np.memmap(folder / "material/neighbors.u32", "<u4", "r").reshape(-1, 3)
    rows = np.memmap(folder / "material/rows.u8", "u1", "r").reshape(-1, 48)
    joined = np.memmap(
        folder.parents[1] / "receiver-analysis" / "v5-matched.bin", stream.ROW, "r"
    )
    records = []
    for key in PATH:
        i = bisect_left(keys, key)
        j = bisect_left(joined["k"], key)
        assert keys[i] == joined[j]["k"] == key
        records.append(
            {
                "key": key,
                "index": i,
                "neighbors": list(map(int, keys[neighbors[i]])),
                "row24": rows[i, :24].tobytes().hex(),
                "entry": j,
                "report": joined[j].tobytes().hex(),
            }
        )
    return {"manifest": stream.PIN, "join_pin": assess.HASH, "records": records}


def registration():
    data = json.loads((HERE / "guide.json").read_bytes())
    assert (
        data["manifest"]
        == stream.PIN
        == sha256((stream.ROOT / "manifest.json").read_bytes()).hexdigest()
    )
    assert data["join_pin"] == assess.HASH
    rows = data["records"]
    assert tuple(r["key"] for r in rows) == PATH
    counts = admit(PATH)
    v = np.frombuffer(b"".join(bytes.fromhex(r["report"]) for r in rows), stream.ROW)
    lead = [(1 + i) // 2 for i in stream.decode(v)[:3]]
    signs = glue.signs((v["reports"] >> 10) & 3, (v["reports"] >> 14) & 3)
    x = glue.chart(v["c"].astype(np.int32), v["b"].astype(np.int32), lead, signs)
    jj = {}
    for i, rec in enumerate(rows):
        home = assess.record(v[i])
        assert home["versions"] == counts[i]
        b = bytes.fromhex(rec["row24"])
        assert (home["key"], home["load"]) == (PATH[i], b[0])
        assert np.array_equal(home["versions"], abs(glue.ORIGINS - x[:, i]).max(axis=1))
        for nbr, rank in zip(rec["neighbors"], ranks(b), strict=True):
            if nbr in PATH and rank:
                jj[i, PATH.index(nbr)] = rank
    assert all(jj[j, i] == rank for (i, j), rank in jj.items())
    links = {k: rank for k, rank in jj.items() if k[0] < k[1]}
    return (
        links,
        glue.contrasts(x).T.tolist(),
        [assess.record(r)["versions"] for r in v],
    )


def clock(path, links):
    pairs = list(pairwise(path))
    edges = [
        (i, i + 1)
        for i in sorted(range(len(pairs)), key=lambda j: links[tuple(sorted(pairs[j]))])
    ]
    sector = v5.Sector(edges, dict.fromkeys(range(len(path)), 1), [0] * len(edges))
    rows = [
        pilot.study([PATH[x] for x in path], side, 5, ordered_edges=edges)
        for side in (0, len(path) - 1)
    ]
    return {
        "contacts": [[edges[i][0] for i in g] for g in sector.layers],
        "trials": rows,
    }


def reading():
    links, xyz, versions = registration()
    return {
        "manifest": stream.PIN,
        "priorities": [links[i, i + 1] for i in range(9)],
        "receipt_positions": xyz,
        "counts": versions,
        "ten": clock(tuple(range(10)), links),
        "nine": clock(tuple(range(9)), links),
        "shortcut": clock((1, 6), links),
    }


if __name__ == "__main__":
    import argparse

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--mounted", action="store_true")
    if cli.parse_args().mounted:
        assert extract() == json.loads((HERE / "guide.json").read_bytes())
    print(json.dumps(reading(), indent=2))
