"""Twelve complete post-pass paths. Optional archive and uniqueness audits."""

import argparse
import json
from pathlib import Path

import numpy as np

from ..world import frames, lens_archive
from ..world.records import assess, glue, stream

FILE = Path(__file__).with_suffix(".json")
JOIN = stream.DEFAULT.parents[2] / "receiver-analysis/v5-matched.bin"


def receipts(data):
    """One record per home, including the distinct double barriers at each path."""
    rows = {}
    for case in data["cases"]:
        for group in (case, case["ext"]):
            for i, name in enumerate(group["keys"]):
                assert name not in rows
                peers, raw = data["material"][str(name)]
                v = np.array(tuple(group["opening"][i]), dtype=stream.ROW)
                assert v["k"] == name
                rows[name] = [
                    name,
                    group["ids"][i],
                    peers,
                    raw,
                    group["offers"][i],
                    group["links"][i],
                    group["matched"][i],
                    v.tobytes().hex(),
                ]
    assert len(rows) == len(data["material"]) == 78
    return dict(sorted(rows.items()))


def _material(row):
    name, _, peers, raw, offers, field, _, opening = row
    b = bytes.fromhex(raw)
    assert len(b) == 14 and len(set(peers)) == 3 and name not in peers
    assert [v & 15 for v in b[4:7]] + list(b[8:14]) + [b[1]] == offers
    v = np.frombuffer(bytes.fromhex(opening), stream.ROW)[0]
    assert b[0] == v["reports"] & 3
    ranks = list(lens_archive.links(row).values())
    assert [e == -128 for e in field[:3]] == [r == 0 for r in ranks]
    assert sum(e for e in field[:3] if e != -128) == field[6] - field[5]
    steady = b[1] == 1 and all(v & 3 == 1 for v in offers[:3]) and field[:3] == [0] * 3
    return ranks, steady


def _path(case, rows):
    names, walls = set(case["keys"]), set(case["ext"]["keys"])
    assert case["bg"] in (0, -3) and case["tag"] in names
    assert case["tag_charge"] != case["bg"]
    assert case["q"] == [
        case["tag_charge"] if n == case["tag"] else case["bg"] for n in case["keys"]
    ]
    assert case["L"] == [1] * len(names) and case["ext"]["L"] == [2] * len(walls)
    assert case["ext"]["q"] == [-3] * len(walls)
    reached, graph = set(), {}
    for i, n in enumerate(case["keys"]):
        graph[n] = set()
        for k, (peer, rank) in enumerate(lens_archive.links(rows[n]).items()):
            assert case["peers"][i][k] == peer or (not rank and not case["peers"][i][k])
            assert case["edges"][i][k] == (bool(rank) and peer in names)
            assert case["blocked"][i][k] == (bool(rank) and peer in walls)
            if not rank:
                continue
            assert peer in names | walls and lens_archive.links(rows[peer])[n] == rank
            j = rows[peer][2].index(n)
            assert rows[peer][5][j] == -rows[n][5][k]
            x = rows[n][4][k]
            assert rows[peer][4][j] == 4 * (x & 3) + (x >> 2)
            if peer in names:
                assert rows[n][5][k] == 0
                graph[n].add(peer)
            else:
                reached.add(peer)
    assert walls == reached and case["all_exits_isolated"]
    assert case["all_slots"] == all(map(all, case["slots"]))
    assert case["inner_flux_zero"] and case["tree"] and case["path"]
    assert sorted(map(len, graph.values())) == [1, 1] + [2] * (len(names) - 2)
    seen = {case["tag"]}
    for _ in names:
        seen |= set().union(*(graph[n] for n in seen))
    assert seen == names


def verify(data):
    """Validate records and all receiver frames. Return the Collider's JSON input."""
    assert (
        data["manifest"] == stream.PIN == stream.digest(stream.ROOT / "manifest.json")
    )
    assert data["join"] == assess.HASH
    rows = receipts(data)
    out = lens_archive.ldc({k - lens_archive.BASE: v for k, v in rows.items()})
    counts = {p[0]: p[2] for p in out["rows"]}
    for view in out["views"]:
        assert len(set(map(tuple, view.values()))) == len(rows)
    for case in data["cases"]:
        _path(case, rows)
        for group in (case, case["ext"]):
            for i, n in enumerate(group["keys"]):
                assert _material(rows[n]) == (group["slots"][i], group["steady"][i])
                assert group["links"][i][:3] == group["E"][i]
                assert group["links"][i][6] == group["q"][i]
                assert group["offers"][i][9] == group["L"][i]
                assert group["t"][i] == counts[n]
                assert group["xyz"][i] == [view[n] for view in out["views"][::7]]
        for j, xyz in enumerate(np.array(case["xyz"]).transpose(1, 0, 2)):
            x, y, z = (xyz[1:] - xyz[0]).T
            assert np.array_equal(y, (1 + j % 2) * z)
            two = np.any(np.outer(x, z) != np.outer(z, x))
            assert case["ranks"][j] == (2 if two else 1)
    return out


def cases():
    data = json.loads(FILE.read_bytes())
    verify(data)
    return data["cases"]


def check_archive(data, folder, join):
    """Indexed reads only. Do not hash large material arrays here."""
    assert stream.digest(folder / "manifest.json") == stream.PIN

    def table(file, dtype, width):
        return np.memmap(folder / "material" / file, dtype, "r").reshape(-1, width)

    keys = table("keys.u64", "<u8", 1)[:, 0]
    peers = table("neighbors.u32", "<u4", 3)
    raw = table("rows.u8", "u1", 48)
    links = table("electric.i8", "i1", 8)
    shared = np.memmap(join, dtype=stream.ROW, mode="r")
    assert len(shared) == data["cohort"]["all"]
    for n, i, p, r, _, e, j, h in receipts(data).values():
        assert keys[i] == n and keys[peers[i]].tolist() == p
        assert raw[i, :14].tobytes().hex() == r and links[i].tolist() == e
        assert shared[j].tobytes().hex() == h


def check_index(data, path):
    """Check membership in an independently supplied full intersection census."""
    assert stream.digest(path) == data["isolated_sha256"]
    idx = np.load(path)
    assert len(idx) == data["cohort"]["common"] and np.all(np.diff(idx) > 0)
    for c in data["cases"]:
        for g in (c, c["ext"]):
            assert idx[g["isolated_idx"]].tolist() == g["matched"]


def _charts(v):
    args = (
        v["c"].astype(int),
        v["b"].astype(int),
        [(1 + d) // 2 for d in stream.decode(v)[:3]],
        glue.signs((v["reports"] >> 10) & 3, (v["reports"] >> 14) & 3),
    )
    x = glue.chart(*args)
    for a in (x, glue.wide(x, *args, 1674)):
        for axis in (1, 2):
            yield frames.coordinates(a.T, axis)


def _key(t):
    """Three signed integers, packed injectively on the checked range."""
    assert abs(t).max() < 32768
    x, y, z = t.astype("i8").T
    return (x << 32) + (y << 16) + z


def multiplicities(rows, blocks):
    """Count only the selected triples in a stream of all shared openings."""
    targets = np.frombuffer(
        b"".join(bytes.fromhex(r[7]) for r in rows.values()), stream.ROW
    )
    wanted = [np.sort(_key(t)) for t in _charts(targets)]
    hits = np.zeros((4, len(rows)), dtype=np.int64)
    for block in blocks:
        for j, t in enumerate(_charts(block)):
            k = _key(t)
            i = wanted[j].searchsorted(k).clip(max=len(rows) - 1)
            hits[j] += np.bincount(i[wanted[j][i] == k], minlength=len(rows))
    return hits


def check_join(data, join):
    """Optional independent full pass. Hash the same stream used for the counts."""
    from hashlib import sha256

    digest = sha256()

    def chunks():
        with join.open("rb") as f:
            while raw := f.read((1 << 18) * stream.ROW.itemsize):
                digest.update(raw)
                yield np.frombuffer(raw, stream.ROW)

    assert join.stat().st_size == data["cohort"]["all"] * stream.ROW.itemsize
    assert np.all(multiplicities(receipts(data), chunks()) == 1)
    assert digest.hexdigest() == assess.HASH


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", action="store_true")
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--isolated", type=Path)
    parser.add_argument("--join", type=Path, default=JOIN)
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    data = json.loads(FILE.read_bytes())
    payload = verify(data)
    if args.archive:
        check_archive(data, args.archive, args.join)
    if args.isolated:
        check_index(data, args.isolated)
    if args.full:
        check_join(data, args.join)
    print(
        json.dumps(
            payload
            if args.ldc
            else {"origins": len(payload["rows"]), "cases": len(data["cases"])}
        )
    )
