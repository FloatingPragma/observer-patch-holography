"""Pre-release registrations only. Recover both appointments from the first end."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from ..world import lens_archive as a
from . import field_sites

FILE = Path(__file__).with_suffix(".json")
PIN = "55b9ce8599cc34c2a89cbbc88426204fffd9e885ef3609e2a309433fb3992a66"


def read():
    payload = FILE.read_bytes()
    assert sha256(payload).hexdigest() == PIN
    return json.loads(payload)


def _world_rows(data):
    # lens_archive.ldc uses only the local opening, key, and initial load check.
    return {
        k - a.BASE: [k, i, peers, b, None, e, j, t]
        for k, i, peers, b, e, j, t, _ in data["rows"]
    }


def verify(data):
    assert (
        data["manifest"]
        == a.stream.PIN
        == a.stream.digest(a.stream.ROOT / "manifest.json")
    )
    assert data["join"] == a.assess.HASH and data["panel"] == list(a.stream.PANEL)
    rows = {r[0]: r for r in data["rows"]}
    index = {r[1]: r[0] for r in rows.values()}
    assert len(index) == len(rows) == len(data["rows"]) == 1723
    raw = {k: bytes.fromhex(r[3]) for k, r in rows.items()}
    ranks = {k: list(a.links(r).values()) for k, r in rows.items()}
    for k, r in rows.items():
        e = r[4]
        assert len(ranks[k]) == 3 and len(raw[k]) == 14
        assert [x == -128 for x in e[:3]] == [not d for d in ranks[k]]
        assert sum(x for x in e[:3] if x != -128) == e[4] - e[3]
        for load, charge in zip(raw[k][:2], e[3:], strict=True):
            assert charge in ({0}, {-3, 0, 1}, {-3})[load]
    world = a.ldc(_world_rows(data))
    times = {k: t for k, _, t, _, _ in world["rows"]}

    def neighbours(k):
        out = []
        for j, d in enumerate(ranks[k]):
            if not d:
                out.append(None)
                continue
            h = index[rows[k][2][j]]
            slot = rows[h][2].index(rows[k][1])
            assert ranks[h][slot] == d and rows[h][4][slot] == -rows[k][4][j]
            code = raw[k][4 + j] & 15
            assert raw[h][4 + slot] & 15 == 4 * (code & 3) + (code >> 2)
            out.append(h)
        return out

    def steady(k):
        return (
            rows[k][7] >= 0
            and rows[k][4][:3] == [0] * 3
            and all(x & 3 == 1 for x in raw[k][4:7])
        )

    result = []
    used = set()
    for first, held in data["homes"]:
        assert steady(first)
        # Identify the partner from the local reports, then compare with its listed name.
        left = neighbours(first)
        (second,) = [k for k in left if raw[k][1] != 2]
        assert second == held and raw[first][1] == raw[second][1] == 1
        right = neighbours(second)
        assert [k for k in right if k is not None and raw[k][1] != 2] == [first]
        homes = [first, second]
        used.update(k for k in left + right if k is not None)
        charges = [rows[k][4][4] for k in homes]
        flux = rows[first][4][left.index(second)]
        assert charges[0] != charges[1] and flux == 0
        result.append(
            {
                "homes": homes,
                "loads": [raw[k][1] for k in homes],
                "charges": charges,
                "flux": flux,
                "priority": [ranks[k] for k in homes],
                "adjacent": [left, right],
                "terminalLoads": [
                    [raw[k][1] if k is not None else None for k in adj]
                    for adj in (left, right)
                ],
                "fields": [
                    [None if e == -128 else e for e in rows[k][4][:3]] for k in homes
                ],
                "times": [times[k] for k in homes],
                "coords": [[v[k] for v in world["views"][::7]] for k in homes],
                "centres": 1 + int(steady(second)),
                "bothIsolated": rows[second][7] >= 0,
            }
        )
    assert used == rows.keys()
    active = {k for r in result for k in r["homes"]}
    assert len(active) == 2 * len(result) == 704
    assert all(len({tuple(view[k]) for k in active}) == 704 for view in world["views"])
    return result, world


def cases():
    return verify(read())[0]


def archive(data, folder, join):
    """Direct indexed reads. Confirm the manifest and lengths without hashing whole material arrays."""
    manifest = folder / "manifest.json"
    assert a.stream.digest(manifest) == a.stream.PIN
    files = json.loads(manifest.read_bytes())["files"]
    rows = data["rows"]
    ids = [r[1] for r in rows]

    def take(file, dtype, width):
        p = folder / "material" / file
        assert p.stat().st_size == files[a.stream.SLICE + "/material/" + file]["bytes"]
        return np.memmap(p, dtype, "r").reshape(-1, width)[ids]

    assert take("keys.u64", "<u8", 1)[:, 0].tolist() == [r[0] for r in rows]
    assert take("neighbors.u32", "<u4", 3).tolist() == [r[2] for r in rows]
    assert [x.tobytes().hex() for x in take("rows.u8", "u1", 48)[:, :14]] == [
        r[3] for r in rows
    ]
    assert take("electric.i8", "i1", 8)[:, [0, 1, 2, 5, 6]].tolist() == [
        r[4] for r in rows
    ]
    v = np.memmap(join, a.stream.ROW, "r")
    assert [v[r[5]].tobytes().hex() for r in rows] == [r[6] for r in rows]


def full(data, join):
    """Recount all 704 selected positions in the full joined stream, independent of the index."""
    digest = sha256()

    def chunks():
        with join.open("rb") as file:
            while block := file.read((1 << 18) * a.stream.ROW.itemsize):
                digest.update(block)
                yield np.frombuffer(block, a.stream.ROW)

    rows = _world_rows(data)
    chosen = {k: rows[k - a.BASE] for pair in data["homes"] for k in pair}
    hits = field_sites.multiplicities(chosen, chunks())
    assert digest.hexdigest() == a.assess.HASH
    targets = np.frombuffer(
        b"".join(bytes.fromhex(r[7]) for r in chosen.values()), a.stream.ROW
    )
    for i, chart in enumerate(field_sites._charts(targets)):
        keys = field_sites._key(chart)
        assert len(np.unique(keys)) == len(keys)
        hits[i] = hits[i][keys.argsort().argsort()]
    flags = {r[0]: r[7] >= 0 for r in data["rows"]}
    assert (hits[:, ::2] == 1).all()
    assert ((hits[:, 1::2] == 1).sum(axis=1) == 156).all()
    assert (hits.max(axis=1) == 17).all()
    assert np.array_equal((hits == 1).all(axis=0), [flags[k] for k in chosen])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--join", type=Path, default=field_sites.JOIN)
    cli.add_argument("--full", action="store_true")
    cli.add_argument("--isolated", type=Path)
    cli.add_argument("--bank", type=Path)
    cli.add_argument("--ldc", action="store_true")
    args = cli.parse_args()
    data = read()
    pairs, world = verify(data)
    if args.archive:
        archive(data, args.archive, args.join)
    if args.full:
        full(data, args.join)
    if args.isolated:
        assert a.stream.digest(args.isolated) == data["isolated"]
        idx = np.load(args.isolated)
        assert np.all(np.diff(idx) > 0)
        for row in data["rows"]:
            i = idx.searchsorted(row[5])
            assert row[7] == (i if i < len(idx) and idx[i] == row[5] else -1)
    if args.bank:
        assert a.stream.digest(args.bank) == data["ldc"]
        bank = json.loads(args.bank.read_bytes())
        assert bank["manifest"] == data["manifest"]
        for case, record in zip(pairs, bank["records"], strict=True):
            for k in case.keys() - {"loads", "flux", "bothIsolated"}:
                if case[k] != record[k]:
                    raise ValueError((case["homes"], k, case[k], record[k]))
    print(
        json.dumps(
            world
            if args.ldc
            else {
                "pairs": len(pairs),
                "bothIsolated": sum(r["bothIsolated"] for r in pairs),
            }
        )
    )
