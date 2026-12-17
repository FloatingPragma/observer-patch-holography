"""Stream bounded panels of the verified seven-receiver overlap in an ordered scan."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from ....receivers import assess, stream

HERE = Path(__file__).resolve().parent
STAGE = stream.DEFAULT.parents[2] / "receiver-analysis"
OFFERS = np.dtype([("pair", "u1", (3,)), ("rank", "<u2", (3,)), ("end", "u1")])
STEP = 1 << 23


def inputs():
    run = stream.read_verified("manifest.json", stream.PIN, stream.ROOT)
    site = stream.HERE
    record = json.loads((site / "loads.json").read_bytes())
    decisions = json.loads((site / "decisions.json").read_bytes())
    assert decisions["manifest_sha256"] == record["manifest_sha256"] == stream.PIN
    assert record["inputs"]["source"] == assess.HASH

    def raw(name):
        return run["files"][stream.SLICE + "/material/" + name]["sha256"]

    assert raw("rows.u8") == decisions["inputs"]["raw_sha256"]
    return {
        "owners": run["owners"],
        "origins": record["origins"],
        "step": STEP,
        "hashes": {
            "index.i32": record["inputs"]["index"],
            "offers.bin": decisions["inputs"]["offers_sha256"],
            "v5-matched.bin": assess.HASH,
            "neighbors.u32": raw("neighbors.u32"),
            "electric.i8": raw("electric.i8"),
        },
        "manifest": stream.PIN,
    }


def panels(stage=STAGE):
    spec = inputs()
    paths = {
        k: stage / ("" if k == "v5-matched.bin" else "contacts") / k
        for k in spec["hashes"]
    }
    hashes = {k: sha256() for k in paths}
    edge = {k: 0 for k in paths}

    def take(name, n, d, cols=1):
        size = np.dtype(d).itemsize * n * cols
        with paths[name].open("rb") as file:
            file.seek(edge[name])
            raw = file.read(size)
            assert len(raw) == size
            edge[name] += size
        hashes[name].update(raw)
        return np.frombuffer(raw, d).reshape((n, cols) if cols > 1 else (n,))

    offset = 0
    for start in range(0, spec["owners"], STEP):
        n = min(spec["owners"] - start, STEP)
        index = take("index.i32", n, "<i4")
        mask = index >= 0
        count = int(mask.sum())
        assert np.array_equal(
            index[mask], np.arange(offset, offset + count, dtype=np.int32)
        )
        a = take("offers.bin", count, OFFERS)
        rows = take("v5-matched.bin", count, stream.ROW)
        peer = take("neighbors.u32", n, "<u4", 3)[mask]
        fields = take("electric.i8", n, "i1", 8)[mask, :3]
        assert np.array_equal(fields != -128, a["rank"] > 0)
        table = np.r_[index - np.int32(offset), np.int32(-1)]
        table[table < 0] = -1
        pos = peer - np.uint32(start)
        pos[pos >= n] = n
        yield start, offset, rows, table[pos], a, fields
        offset += count
    assert offset == spec["origins"] and all(
        paths[k].stat().st_size == edge[k] for k in paths
    )
    assert {k: h.hexdigest() for k, h in hashes.items()} == spec["hashes"]


def select(rows, peer, a, fields):
    """Only read the unaffected incoming half of each receiving contact."""
    n = len(a)
    if not n:
        return
    s = a["rank"].argsort(axis=1)
    slots = [s[:, i] for i in range(3)]
    x = np.arange(n, dtype=np.int32)
    orders = [a["rank"][x, k] for k in slots]
    load = [a["pair"][x, k] & 3 for k in slots]
    last = peer[x, slots[2]]
    penultimate = peer[x, slots[1]]
    first = np.where(
        (orders[0] > 0) & (load[0] != 1),
        np.where(load[0] == 0, 0, -3) + fields[x, slots[0]],
        99,
    )
    prev = np.where(load[1] == 1, first, np.where(load[1] == 0, 0, -3))
    final = np.where((orders[1] > 0) & (prev < 20), prev + fields[x, slots[1]], 99)

    # Seed the test with just A's own load and its independently certified charge.
    def starters(k, cert, targets, target_slot):
        left = x[
            (load[k] == 1)
            & (orders[k] > 0)
            & ((cert == 0) | (cert == -3))
            & (targets >= 0)
        ]
        right = targets[left]
        b = np.where(cert[left] == 0, 0, 2)
        ok = (penultimate[right] == left) & (orders[1][right] == orders[k][left])
        ok &= load[target_slot][right] == b
        return left[ok], right[ok], b[ok]

    def finish(u):
        v = last[u]
        return v, (v >= 0) & (last[v] == u) & (orders[2][u] == orders[2][v])

    l, r, bg = starters(1, first, penultimate, 1)
    c, ok = finish(l)
    d, good = finish(r)
    ok &= good & (c != d) & (load[-1][c] == bg) & (load[-1][d] == bg)
    yield "fork", np.column_stack([v[ok] for v in (l, r, c, d)])

    l, r, bg = starters(2, final, last, 1)
    path = [l, r]
    for length in range(1, 4):
        u = path[-1]
        d, good = finish(u)
        good &= (load[-1][d] == 1) & (final[d] != 99) & (final[d] != final[path[0]])
        yield str(length), np.column_stack([v[good] for v in (*path, d)])
        if length == 3:
            break
        onward = (d >= 0) & (penultimate[d] == u) & (orders[1][d] == orders[2][u])
        onward &= load[1][d] == bg
        path = [v[onward] for v in (*path, d)]
        bg = bg[onward]


def raw(stage=STAGE):
    """Freeze the comparison rows. Slots are in each owner's own order of ports."""
    home = np.dtype(
        [
            ("index", "<u4"),
            ("joined", stream.ROW),
            ("offer", OFFERS),
            ("field", "i1", (3,)),
            ("peer", "<i4", (3,)),
        ]
    )
    tables = {k: [] for k in ("fork", "1", "2", "3")}
    for start, offset, rows, peer, a, fields in panels(stage):
        for key, ix in select(rows, peer, a, fields):
            d = np.empty(ix.shape, home)
            d["index"] = ix + offset
            d["joined"], d["offer"], d["field"] = rows[ix], a[ix], fields[ix]
            p = peer[ix]
            d["peer"] = np.where(p >= 0, p + offset, -1)
            tables[key].append(d)
        print(start, len(rows), [sum(map(len, t)) for t in tables.values()], flush=True)
    return {k: np.concatenate(v) for k, v in tables.items()}


if __name__ == "__main__":
    import sys

    np.savez(sys.argv[1], **raw())
