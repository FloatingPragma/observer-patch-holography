"""Extract the v5 local predecessors of both ends and their two exterior barriers."""

import json
from bisect import bisect_left
from hashlib import sha256
from pathlib import Path

import numpy as np

from ...research.holography.receivers import assess, stream
from ..world.frames import admit

HERE = Path(__file__).resolve().parent
PANEL = HERE / "panel.json"
ROOT = stream.ROOT
C = stream.PANEL[0]
A = stream.PANEL[2]
F, T, H, X = C - 1, C - 3, C - 4, C + 43
GUARD = (C, A, F, H)


def predecessors(read):
    """Close backwards at both holders, comparing ranks only along a local list."""
    edges = {}

    def earlier(a, stop):
        for b, rank in read(a):
            pair = min(a, b), max(a, b)
            if 0 < rank < stop and pair not in edges:
                edges[pair] = rank
                earlier(a, rank)
                earlier(b, rank)

    for key in GUARD:
        earlier(key, 65536)
    return edges


def ranks(row):
    return [int.from_bytes(row[i : i + 2], "little") for i in (8, 10, 12)]


def extract(folder=stream.DEFAULT.parent, joint=None):
    """Optional bounded read of a local publication and stream.extract's seven-way join."""
    assert sha256((folder / "manifest.json").read_bytes()).hexdigest() == stream.PIN

    def table(name, dtype, width):
        return np.memmap(folder / "material" / name, dtype, "r").reshape(-1, width)

    keys = table("keys.u64", "<u8", 1)[:, 0]
    adj = table("neighbors.u32", "<u4", 3)
    rows = table("rows.u8", "u1", 48)
    visits = table("visits.u8", "u1", 12)
    electric = table("electric.i8", "i1", 8)
    chosen = {}

    def read(k):
        if k not in chosen:
            i = bisect_left(keys, k)
            assert keys[i] == k
            chosen[k] = {
                "index": i,
                "neighbors": list(map(int, keys[adj[i]])),
                "row24": rows[i, :24].tobytes().hex(),
                "visits": visits[i].tobytes().hex(),
                "electric": electric[i].tobytes().hex(),
            }
        r = chosen[k]
        return zip(r["neighbors"], ranks(bytes.fromhex(r["row24"])), strict=True)

    predecessors(read)
    joined = np.memmap(
        joint or folder.parents[1] / "receiver-analysis" / "v5-matched.bin",
        stream.ROW,
        "r",
    )
    first = {}
    for k in (T, H, F, A, C):
        i = bisect_left(joined["k"], k)
        assert joined[i]["k"] == k
        first[str(k)] = [i, joined[i].tobytes().hex()]
    return {
        "manifest": stream.PIN,
        "join_pin": assess.HASH,
        "first": first,
        "homes": {str(k): chosen[k] for k in sorted(chosen)},
    }


def read_panel():
    data = json.loads(PANEL.read_text())
    assert data["manifest"] == stream.PIN and data["join_pin"] == assess.HASH
    manifest = (ROOT / "manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == data["manifest"]
    run = json.loads(manifest)
    assert (run["seed"], run["shot"]) == (2026120202, 0)
    homes = {int(k): v for k, v in data["homes"].items()}
    shared = dict(zip(homes, admit(homes), strict=True))
    for k, rec in homes.items():
        rec["row"] = bytes.fromhex(rec["row24"])
        rec["v"] = bytes.fromhex(rec["visits"])
        rec["e"] = np.frombuffer(bytes.fromhex(rec["electric"]), "i1").tolist()
        rec["order"] = dict(zip(rec["neighbors"], ranks(rec["row"]), strict=True))
        for s, rank in enumerate(rec["order"].values()):
            assert (rank == 0) == (rec["row"][4 + s] >> 4 == 3)
            assert (rec["e"][s] == -128) == (rank == 0)
    edges = predecessors(lambda k: homes[k]["order"].items())
    assert set(homes) == {k for edge in edges for k in edge}
    for (a, b), rank in edges.items():
        assert homes[a]["order"][b] == homes[b]["order"][a] == rank

    def priority(pair):
        return sorted((homes[k]["row"][14:22][::-1] for k in pair), reverse=True)

    ordered = sorted(edges, key=priority, reverse=True)
    for k in homes:
        local = [edges[e] for e in ordered if k in e]
        assert local == sorted(set(local))
    first = {}
    for name, (_, raw) in data["first"].items():
        r = assess.record(np.frombuffer(bytes.fromhex(raw), stream.ROW)[0])
        assert int(name) == r["key"] and r["load"] == homes[int(name)]["row"][0]
        first[int(name)] = r["versions"]
        assert shared[int(name)] == r["versions"]
    return homes, ordered, first


if __name__ == "__main__":
    assert extract() == json.loads(PANEL.read_text())
