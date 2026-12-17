"""Predict masked port partners, first receipt counts and supplier slots on Level 202."""

import argparse
import hashlib
import json

import numpy as np

from . import aligned, slice
from .registration import HERE

ROOT = 1597151118
CHUNK = 250000
STEP = np.array([[1, 0], [0, 1], [0, 0]], dtype=np.int32)
DOMAIN = np.array([[3, 1, 10], [0, 2, 8]], dtype=np.int8)
SAVE = HERE / "offers.npz"
RESULT = HERE / "routes.json"


def chunks(k):
    for i in range(0, k, CHUNK):
        yield np.s_[i : i + CHUNK]


def mounted():
    src, keys, nodes, _, versions, replies, peers, _, ports, vote, _ = (
        slice.read_inputs(slice.BASE)
    )
    local, _ = aligned.read()
    assert src["files_sha256"] == local["files_sha256"]
    lookup = np.full(len(keys), -1, dtype=np.int32)
    lookup[nodes] = np.arange(len(nodes), dtype=np.int32)
    n = len(nodes)
    data = {
        "name": keys[nodes],
        "clock": versions,
        "supplier": replies // 4,
        "ports": np.empty((n, 3), dtype=np.uint8),
        "offers": vote[nodes],
        "native": np.empty((n, 3), dtype=np.int32),
    }
    for s in chunks(n):
        data["ports"][s] = ports[nodes[s]]
        data["native"][s] = lookup[peers[nodes[s]]]
    return data


def window(d):
    _, p = aligned.read()
    ix = np.searchsorted(d["name"], p["names"])
    assert np.array_equal(d["name"][ix], p["names"])
    relabel = np.full(len(d["name"]), -1, dtype=np.int32)
    relabel[ix] = np.arange(len(ix))
    nb = d["native"][ix]
    return {
        k: v[ix] if k != "native" else np.where(nb < 0, -1, relabel[nb])
        for k, v in d.items()
    }


def original(d):
    # Convert the holders' three local slot numbers to the order u,v,w.
    # The raw peer identity and consent are withheld from the locator.
    n = len(d["name"])
    h = (d["ports"] == 0).any(axis=1).astype(np.int8)
    slot = np.empty((n, 3), dtype=np.int8)
    offers = np.empty_like(slot, dtype=bool)
    native = np.empty_like(d["native"])
    for s in chunks(n):
        p = d["ports"][s]
        found = p[:, :, None] == DOMAIN[h[s], None, :]
        assert np.all(found.sum(1) == 1)
        j = found.argmax(axis=1).astype(np.int8)
        slot[s] = j
        native[s] = np.take_along_axis(d["native"][s], j, axis=1)
        offers[s] = (d["offers"][s, None] >> j) & 1
    # On one end mark at most one outward setting, from the ID
    # alone. No neighbour, clock or offer is used to choose the mask.
    cut = ((d["name"] * np.uint64(2654435761)) >> 28).astype(np.uint8) & 15
    mask = (cut[:, None] == np.arange(3)) & (h[:, None] == 0)
    for k in range(3):
        j = native[:, k]
        take = np.flatnonzero(j >= 0)
        assert np.all(h[take] != h[j[take]])
        assert np.array_equal(native[j[take], k], take)
        mask[take, k] |= mask[j[take], k]
    return h, slot, offers, native, mask


def agree(peer, offers):
    result = np.full_like(peer, -1)
    for k in range(3):
        j = peer[:, k]
        take = (j >= 0) & offers[:, k] & offers[j, k]
        result[take, k] = j[take]
    return result


def walk(graph, root, h, root_slots):
    # No journal count, counterpart port index, or offer enters here.
    # Use one tree step for each discovered holder. Retain the least
    # slot at the root on *any* shortest route for the receipt test.
    n = len(h)
    count = np.full(n, -1, dtype=np.int32)
    count[root] = 0
    coord = np.zeros((n, 2), dtype=np.int32)
    via = np.full(n, 3, dtype=np.uint8)
    front = np.array([root], dtype=np.int32)
    layer = 0
    while len(front):
        layer += 1
        nb = graph[front]
        i, k = np.nonzero((nb >= 0) & (count[nb] < 0))
        to = nb[i, k]
        prev = front[i]
        nxt, sel = np.unique(to, return_index=True)
        parent = prev[sel]
        coord[nxt] = coord[parent] + (1 - 2 * h[parent, None]) * STEP[k[sel]]
        count[nxt] = layer
        np.minimum.at(via, to, root_slots[k] if layer == 1 else via[prev])
        front = nxt
    return count, via, coord


def infer(coord, h, placed):
    # Inverse of the three calibrated vectors. Within either plane
    # the two integer coordinates distinguish sites. The only unit
    # displacements are +/- the three single steps between planes.
    lo = coord.min(axis=0) - 1
    span = coord.max(axis=0) - lo + 2
    cells = int(span[0]) * int(span[1]) * 2
    assert cells < 100_000_000
    ids = ((coord[:, 0] - lo[0]) * span[1] + coord[:, 1] - lo[1]) * 2 + h
    table = np.full(cells, -1, dtype=np.int32)
    good = np.flatnonzero(placed).astype(np.int32)
    table[ids[good]] = good
    assert np.array_equal(table[ids[good]], good)
    predicted = np.full((len(h), 3), -1, dtype=np.int32)
    for k, (dx, dy) in enumerate(STEP):
        move = 1 + 2 * (dx * span[1] + dy)
        predicted[good, k] = table[
            ids[good] + move * (1 - 2 * h[good].astype(np.int32))
        ]
    return predicted


def score(d, masked):
    h, slots, offers, native, withheld = original(d)
    root = np.searchsorted(d["name"], ROOT)
    assert d["name"][root] == ROOT and h[root] == 0
    graph = agree(native, offers)
    train = np.where(withheld, -1, graph) if masked else graph
    counts, _, coord = walk(train, root, h, slots[root])
    seen = counts >= 0
    expected = infer(coord, h, seen)
    # Score only pairs whose two endpoints have been placed. Retain
    # the number of ports and mutual links lost outside the domain.
    result = {
        "holders": len(h),
        "placed": int(seen.sum()),
        "tree_links": int(seen.sum() - 1),
        "all_links": int((graph >= 0).sum() // 2),
    }
    test = withheld if masked else np.ones_like(withheld)
    band = (h[:, None] == 0) & test
    result["candidate_ports"] = int(((native >= 0) & band).sum())
    result["candidate_enrolled"] = int(((graph >= 0) & band).sum())
    scoped = (native >= 0) & seen[:, None] & seen[native]
    assert np.array_equal(np.where(scoped, native, -1), expected)
    rebuilt = agree(expected, offers)
    assert np.array_equal(rebuilt, np.where(scoped, graph, -1))
    result["tested_partners"] = int(((expected >= 0) & band).sum())
    result["tested_enrolled"] = int(((rebuilt >= 0) & band).sum())
    result["tested_declined"] = result["tested_partners"] - result["tested_enrolled"]
    result["outside_or_unplaced"] = (
        result["candidate_ports"] - result["tested_partners"]
    )
    after, slot2, recheck = walk(rebuilt, root, h, slots[root])
    assert np.array_equal(coord, recheck)
    assert (after[seen] >= d["clock"][seen]).all()
    match = seen & (d["clock"] == after)
    result["first_count_exact"] = int(match.sum())
    result["count_and_slot_exact"] = int((match & (d["supplier"] == slot2)).sum())
    result["shortened_by_predictions"] = int((seen & (after < counts)).sum())
    short = d["clock"] <= 64
    result["through_64"] = [
        int(short.sum()),
        int((match & short & (d["supplier"] == slot2)).sum()),
    ]
    ideal = (
        abs(coord[:, 0]) + abs(coord[:, 1]) + abs(h - coord.sum(axis=1, dtype=np.int32))
    )
    excess = d["clock"] - ideal
    assert (excess[seen] >= 0).all() and not np.any(excess[seen] % 2)
    result["minimum_count_exact"] = int((seen & (excess == 0)).sum())
    high = np.where(seen, excess, -1).argmax()
    result["largest_excess"] = [
        int(d["name"][high]),
        int(ideal[high]),
        int(d["clock"][high]),
    ]
    result["layers"] = [int(((h == j) & seen).sum()) for j in (0, 1)]
    # Independent commitments to both sets of integer coordinates.
    result["mn_sha256"] = hashlib.sha256(
        coord.astype("<i4", copy=False).tobytes()
    ).hexdigest()
    return result


def boundary_routes(d, w):
    """An explicit shortest detour outside the box for each delayed receipt."""
    h, slot, offers, peer, _ = original(w)
    root = np.searchsorted(w["name"], ROOT)
    count, _, _ = walk(agree(peer, offers), root, h, slot[root])
    inside = set(map(int, w["name"]))
    out = []
    for i in np.flatnonzero(count > w["clock"]):
        site = int(w["name"][i])
        k = int(np.searchsorted(d["name"], site))
        path = [site]
        while d["clock"][k] > 0:
            j = next(
                s
                for s, v in enumerate(d["native"][k])
                if v >= 0
                and (int(d["offers"][k]) >> s) & 1
                and d["clock"][v] + 1 == d["clock"][k]
                and any(
                    u == k and (int(d["offers"][v]) >> t) & 1
                    for t, u in enumerate(d["native"][v])
                )
            )
            k = d["native"][k, j]
            path.append(int(d["name"][k]))
        assert path[-1] == ROOT and len(path) == w["clock"][i] + 1
        outside = [u for u in path if u not in inside]
        assert outside
        out.append(
            {
                "origin": site,
                "reported": len(path) - 1,
                "inside_only": int(count[i]),
                "outside": outside,
                "to_observer_0": path,
            }
        )
    return out


def read():
    result = json.loads(RESULT.read_bytes())
    with np.load(SAVE, allow_pickle=False) as f:
        d = dict(f)
    assert {k: hashlib.sha256(v.tobytes()).hexdigest() for k, v in d.items()} == result[
        "patch_sha256"
    ]
    return result, d


def run(store):
    d = mounted()
    w = window(d)
    result = {
        "manifest_sha256": slice.MANIFEST,
        "observer_0": ROOT,
        "boundary_routes": boundary_routes(d, w),
        "patch_sha256": {
            k: hashlib.sha256(v.tobytes()).hexdigest() for k, v in w.items()
        },
    }
    for name, x in (("patch", w), ("prefix", d)):
        for masked in (True, False):
            row = score(x, masked)
            result[name + ("_masked" if masked else "_full")] = row
            print(name, masked, row, flush=True)
    if store:
        np.savez_compressed(SAVE, **w)
        RESULT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        expected, patch = read()
        assert expected == result
        for k in w:
            assert np.array_equal(w[k], patch[k])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--store", action="store_true")
    run(parser.parse_args().store)
