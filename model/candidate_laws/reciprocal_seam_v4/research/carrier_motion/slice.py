"""Read the registered Level 202 prefix. Check all contacts between its origins."""

import argparse
import hashlib
import io
import json
from pathlib import Path

import numpy as np

from .registration import HERE, MOUNT, RELEASE, RUNS, digest

RUN = "level202-r3000"
MANIFEST = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
BASE = MOUNT / RELEASE / "observations"
LIMIT = 3000
LOCAL = 16
RADIUS = 32
# Home type 0 uses 3,1,10. Type 1 uses 0,2,8. The last coefficient
# equals type minus the first two. No screen coordinates enter this table.
STEPS = {3: (1, 0), 1: (0, 1), 10: (0, 0), 0: (-1, 0), 2: (0, -1), 8: (0, 0)}
PEER = {3: 0, 1: 2, 10: 8, 0: 3, 2: 1, 8: 10}
SCALES = tuple(2**i for i in range(10))


def read_inputs(base):
    path = base / RUN / "manifest.json"
    assert digest(path) == MANIFEST
    manifest = json.loads(path.read_bytes())
    assert manifest["release"] == RELEASE and manifest["run"] == RUN
    assert manifest["last_exact_version"] == LIMIT
    n = manifest["owners"]
    checked = {}

    def check(name):
        path = base / RUN / name
        item = manifest["files"][RUN + "/" + name]
        assert path.stat().st_size == item["bytes"]
        with path.open("rb") as f:
            h = hashlib.file_digest(f, "sha256").hexdigest()
        assert h == item["sha256"]
        checked[name] = h
        return path

    receipt = json.loads(check("level202-central.json").read_bytes())
    offset = int(receipt["observer_native_address"]) - int(receipt["key_offset_base"])
    assert receipt["buffered_owners"] == n
    journal = check(receipt["journal"])
    assert (
        digest(RUNS / RUN / journal.name)
        == receipt["journal_file_sha256"]
        == checked[journal.name]
    )
    with np.load(journal, allow_pickle=False) as z:
        ids = z["offset_delta"].cumsum()
        versions = z["version_delta"].cumsum(dtype=np.int32)
        readings = z["port_and_load"]
    assert len(ids) == len(versions) == len(readings) == manifest["origin_count"]
    assert versions.min() == 0 and versions.max() == LIMIT
    assert np.all(ids[1:] > ids[:-1])

    def data(name, dtype, cols=1):
        path = check("material/" + name)
        return np.memmap(
            path, mode="r", dtype=dtype, shape=(n, cols) if cols > 1 else (n,)
        )

    keys = data("keys.u64", "<u8")
    assert np.all(keys[1:] > keys[:-1])
    nodes = np.searchsorted(keys, ids).astype(np.int32)
    assert np.array_equal(keys[nodes], ids)
    core = data("core-mask.u8", "u1")
    assert np.all(core[nodes] == 1)
    where = np.flatnonzero(versions == 0)
    assert len(where) == 1 and int(ids[where[0]]) == offset
    origin = int(nodes[where[0]])
    rows = data("rows.u8", "u1", 48)
    members = data("neighbors.u32", "<u4", 3)
    back = data("reverse.u8", "u1", 3)
    ports = data("ports.u8", "u1", 3)
    vote = rows[:, 7].copy()
    for start in range(0, len(nodes), 250000):
        s = slice(start, start + 250000)
        assert np.array_equal(rows[nodes[s], 0], readings[s] % 4)
        assert (rows[nodes[s], 47] == 1).all()
    provenance = {
        "release": RELEASE,
        "run": RUN,
        "seed": manifest["seed"],
        "manifest_sha256": MANIFEST,
        "files_sha256": checked,
        "receiver_offset": offset,
        "last_version": LIMIT,
        "origins": len(nodes),
    }
    return (
        provenance,
        keys,
        nodes,
        origin,
        versions,
        readings,
        members,
        back,
        ports,
        vote,
        rows,
    )


def integrate(nodes, origin, versions, readings, members, back, ports, vote):
    n = len(ports)
    # The journal gives a radial ordering and the first slot at home.
    # The other slots on each path come from the mutual enrolments.
    depth = np.full(n, LIMIT + 1, dtype=np.int16)
    depth[nodes] = versions
    perm = np.argsort(versions, kind="stable").astype(np.int32)
    order = nodes[perm]
    slots = readings[perm] // 4
    stops = versions[perm].searchsorted(np.arange(LIMIT + 2))
    del perm
    xy = np.zeros((n, 2), dtype=np.int16)
    via = np.full(n, 3, dtype=np.uint8)
    shifts = np.zeros((12, 2), dtype=np.int16)
    for p, step in STEPS.items():
        shifts[p] = step
    counts = np.zeros(12, dtype=np.int64)
    reverse = np.full(12, 255)
    for p, q in PEER.items():
        reverse[p] = q
    assert order[0] == origin and slots[0] == 3
    for v in range(1, LIMIT + 1):
        section = slice(stops[v], stops[v + 1])
        ix = order[section]
        j = members[ix]
        h = back[ix]
        assert (j < n).all() and (h < 3).all()
        assert (members[j, h] == ix[:, None]).all()
        assert (back[j, h] == np.arange(3)).all()
        eligible = ((vote[ix, None] >> np.arange(3)) & (vote[j] >> h) & 1).astype(bool)
        before = (depth[j] == v - 1) & eligible
        assert before.any(axis=1).all()
        assert not ((depth[j] < v - 1) & eligible).any()
        assert not ((depth[j] > v + 1) & eligible).any()
        # Reconstruct the smallest receiving slot at observer 0 among
        # shortest enrolled relays. This is a journal comparison only.
        if v == 1:
            via[ix] = np.where(before, h, 3).min(axis=1)
        else:
            via[ix] = np.where(before, via[j], 3).min(axis=1)
        assert (via[ix] == slots[section]).all(), v
        left, right = np.nonzero(before)
        p = ports[ix[left], right]
        q = ports[j[left, right], h[left, right]]
        assert (reverse[p] == q).all()
        assert np.isin(p, [0, 2, 8] if v % 2 else [3, 1, 10]).all()
        assert (
            np.sort(ports[ix], axis=1) == ([0, 2, 8] if v % 2 else [1, 3, 10])
        ).all()
        assert (np.abs(depth[j][eligible] - v) == 1).all()
        counts += np.bincount(q, minlength=12)
        # Place by one earlier neighbour and check every redundant report.
        candidate = xy[j[left, right]] - shifts[p]
        xy[ix[left]] = candidate
        assert np.array_equal(xy[ix[left]], candidate)
    assert sorted(ports[origin]) == [1, 3, 10]
    assert (depth[members[origin]] == 1).all()
    return xy, counts, order[: stops[LOCAL + 1]], depth, via


def sizes(xy, nodes, versions):
    ab = xy[nodes]
    # Exact injectivity, with no distances rounded.
    assert abs(ab).max() <= LIMIT
    key = (ab[:, 0].astype(np.int64) + LIMIT) * (2 * LIMIT + 1) + ab[:, 1] + LIMIT
    key = 2 * key + versions % 2
    key.sort()
    assert (key[1:] > key[:-1]).all()
    del key
    even = ab[versions % 2 == 0]
    u, v = even.T
    take = (u + v) % 2 == 0
    i = (u[take] + v[take]) // 2
    j = (u[take] - v[take]) // 2
    table = []
    for radius in SCALES:
        mask = (abs(i) <= radius) & (abs(j) <= radius)
        bins = np.bincount(i[mask] + radius, minlength=2 * radius + 1)
        unordered = int(bins @ (bins - 1)) // 2
        side = len(bins)
        table.append(
            {
                "radius": radius,
                "sites": int(bins.sum()),
                "least_row": int(bins.min()),
                "unordered_pairs": unordered,
                "capacity": side * side * (side - 1) // 2,
            }
        )
    return table


def changes(rows, nodes, xy, depth, keys, members, back, ports, vote, deposit):
    """Use only local double-to-vacancy service reports with both ends seen."""
    packets = []
    for start in range(0, len(nodes), 250000):
        take = nodes[start : start + 250000]
        reports = rows[take, 4:7]
        assert ((reports >> 4 == 1).sum(axis=1) <= 1).all()
        k, slot = np.nonzero(reports == 18)  # strict, own 2 and opposite 0
        frm = take[k]
        to = members[frm, slot]
        rev = back[frm, slot]
        assert (rows[to, 4 + rev] == 24).all()
        assert (rows[frm, 0] == 2).all() and (rows[to, 0] == 0).all()
        assert (rows[frm, 1] == 1).all() and (rows[to, 1] == 1).all()
        assert ((vote[frm] >> slot.astype("u1")) & (vote[to] >> rev) & 1).all()
        pick = (depth[frm] % 2 == 0) & (depth[to] <= LIMIT)
        frm, to, slot, rev = frm[pick], to[pick], slot[pick], rev[pick]
        a, b = xy[frm].T
        i, j = a + b, a - b
        p, q = ports[frm, slot], ports[to, rev]
        change = xy[to] - xy[frm]
        assert np.array_equal(change[:, 0], (p == 3).astype(int))
        assert np.array_equal(change[:, 1], (p == 1).astype(int))
        assert ((p == 3) & (q == 0) | (p == 1) & (q == 2) | (p == 10) & (q == 8)).all()
        grid = (i % 2 == 0) & (abs(i) <= 2 * SCALES[-1]) & (abs(j) <= 2 * SCALES[-1])
        packets.append(np.stack([i // 2, j // 2, p, frm, to, slot, rev], axis=1)[grid])
    moves = np.concatenate(packets)
    assert np.unique(moves[:, 3:5]).size == 2 * len(moves)
    i, j, p, frm, to, slot, rev = moves.T
    deposit["writes"] = np.column_stack([keys[frm], keys[to]]).astype("<u8")
    deposit["reports"] = np.column_stack(
        [i, j, p, ports[to, rev], rows[frm, 4 + slot], rows[to, 4 + rev], xy[to]]
    ).astype("<i2")
    order = np.lexsort((j, i))
    # Sort by initial row and then by transverse position. Count all
    # pairs in that order, not just ones which pass the final test.
    by_port = {3: "u", 1: "v", 10: "w"}
    stats = {a + b: 0 for a in "uvw" for b in "uvw"}
    examples = {}
    earlier = {}
    for t in order:
        x, _y, port = map(int, moves[t, :3])
        if x not in earlier:
            earlier[x] = {a: [] for a in "uvw"}
        name = by_port[port]
        for a, prev in earlier[x].items():
            if not prev:
                continue
            cat = a + name
            stats[cat] += len(prev)
            # A short witness per class, with a deterministic tie break.
            q = prev[-1]
            score = (int(depth[frm[q]]) + int(depth[frm[t]]), int(q), int(t))
            examples[cat] = min(examples.get(cat, score), score)
        earlier[x][name].append(t)

    def receipt(s):
        x, y, _port, f, t, h, l = map(int, moves[s])
        return {
            "start_ij": [x, y],
            "start": [
                int(keys[f]),
                int(depth[f]),
                h,
                int(ports[f, h]),
                int(rows[f, 4 + h]),
            ],
            "end": [
                int(keys[t]),
                int(depth[t]),
                l,
                int(ports[t, l]),
                int(rows[t, 4 + l]),
            ],
            "end_ab": xy[t].tolist(),
            "home_loads": [int(rows[f, 0]), int(rows[t, 0])],
            "settled_loads": [int(rows[f, 1]), int(rows[t, 1])],
        }

    total = sum(stats.values())
    matched = sum(stats[k] for k in ("uu", "uv", "vu", "vv", "ww"))
    return {
        "radius": SCALES[-1],
        "writes": len(moves),
        "starts": total,
        "aligned_at_end": matched,
        "lost_alignment": total - matched,
        "by_port_pair": stats,
        "witnesses": {
            k: [receipt(a), receipt(b)] for k, (_, a, b) in sorted(examples.items())
        },
    }


def patch(keys, xy, depth, members, back, ports, vote):
    # Keep the complete induced patch, including missing links. A and B
    # will reconstruct the counts on it from different anchors.
    inside = (
        (depth <= LIMIT)
        & (np.abs(xy[:, 0] + xy[:, 1]) <= 2 * RADIUS)
        & (np.abs(xy[:, 0] - xy[:, 1]) <= 2 * RADIUS)
    )
    index = np.flatnonzero(inside)
    peers = members[index]
    opposite = back[index]
    used = inside[peers] & (
        ((vote[index, None] >> np.arange(3)) & (vote[peers] >> opposite) & 1) == 1
    )
    return {
        "names": keys[index].astype("<u8"),
        "versions": depth[index].astype("<i2"),
        "ab": xy[index].astype("<i2"),
        "ports": ports[index],
        "adjacent": np.where(used, np.searchsorted(index, peers), -1).astype("<i4"),
    }


def survey(base=BASE):
    info, keys, nodes, origin, versions, readings, members, back, ports, vote, rows = (
        read_inputs(base)
    )
    xy, counts, local, depth, via = integrate(
        nodes, origin, versions, readings, members, back, ports, vote
    )
    info["pairs_by_home_type"] = {
        f"{p}/{PEER[p]}": int(counts[p] + counts[PEER[p]]) for p in (3, 1, 10)
    }
    info["contacts"] = int(counts.sum())
    info["redundant_contacts"] = info["contacts"] - len(nodes) + 1
    info["matched_boxes"] = sizes(xy, nodes, versions)
    deposit = patch(keys, xy, depth, members, back, ports, vote)
    info["strict"] = changes(
        rows, nodes, xy, depth, keys, members, back, ports, vote, deposit
    )
    info["patch"] = {
        "radius": RADIUS,
        "count": len(deposit["names"]),
        "array_sha256": {
            k: hashlib.sha256(v.tobytes()).hexdigest() for k, v in deposit.items()
        },
    }
    local_set = set(map(int, local))
    records = []
    for node in local:
        contacts = []
        for slot, other in enumerate(members[node]):
            if int(other) not in local_set:
                continue
            h = int(back[node, slot])
            if (int(vote[node]) >> slot) & (int(vote[other]) >> h) & 1:
                contacts.append([int(ports[node, slot]), int(keys[other])])
        records.append(
            [
                int(keys[node]),
                int(depth[node]),
                int(via[node]),
                *map(int, xy[node]),
                contacts,
            ]
        )
    return {"source": info, "through_version": LOCAL, "origins": records}, deposit


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=BASE)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result, arrays = survey(args.base)
    receipt = json.dumps(result, separators=(",", ":")) + "\n"
    if args.verify:
        assert (HERE / "slice.json").read_text() == receipt
        with np.load(HERE / "slice.npz", allow_pickle=False) as f:
            for k, v in arrays.items():
                np.testing.assert_array_equal(f[k], v)
    else:
        with io.BytesIO() as stream:
            np.savez_compressed(stream, **arrays)
            (HERE / "slice.npz").write_bytes(stream.getvalue())
        print(receipt, end="")
