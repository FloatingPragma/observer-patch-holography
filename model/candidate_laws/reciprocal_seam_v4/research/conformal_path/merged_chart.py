"""Check archived enrollment, native geometry and observer 0's component.

The histories of the free field are separate experiments on this chart.
No full-array data from the external drive are written into the repository.
"""

import json
from hashlib import file_digest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy import sparse as sp
from scipy.sparse.csgraph import connected_components, shortest_path

from .receiver import MOUNT, RELEASE, RUNS, SEED


def checksum(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def load(level):
    """Use only the enrollment column on the registered level."""
    index = RUNS / "manifest.json"
    meta = json.loads(index.read_bytes())
    if meta["release"] != RELEASE:
        raise ValueError("Incorrect registration")
    ref = {
        "level": level,
        "seed": SEED,
        "release": RELEASE,
        "index_sha256": checksum(index),
    }
    if level == 8:
        root = MOUNT / RELEASE / "observations"
        manifest = root / "level8/manifest.json"
        details = json.loads(manifest.read_bytes())
        if (
            details["release"] != RELEASE
            or int(details["seed"]) != SEED
            or not details["closure_certified"]
        ):
            raise ValueError("Unexpected archive")
        ref["run_manifest_sha256"] = checksum(manifest)

        def checked(key):
            key = "level8/" + key
            path = root / key
            f = details["files"][key]
            if path.stat().st_size != f["bytes"] or checksum(path) != f["sha256"]:
                raise ValueError("Archive data mismatch")
            ref[Path(key).name] = f["sha256"]
            return path

        n = details["owners"]
        p = np.fromfile(checked("material/neighbors.u32"), "<u4").reshape(n, 3)
        r = np.fromfile(checked("material/reverse.u8"), np.uint8).reshape(n, 3)
        offers = np.memmap(checked("material/rows.u8"), np.uint8, "r", shape=(n, 48))[
            :, 7
        ].copy()
        jp = checked("level8-observer0-journal.npz")
        receipt = json.loads((RUNS / "level8-observer0.json").read_bytes())
        if (
            ref[jp.name] != receipt["journal_file_sha256"]
            or receipt["origin_count"] != details["origin_count"]
        ):
            raise ValueError("Different journal")
        with np.load(jp, allow_pickle=False) as j:
            ids = np.cumsum(j["offset_delta"], dtype=np.uint64)
            times = np.cumsum(j["version_delta"], dtype=np.int64)
        if (
            len(ids) != details["origin_count"]
            or len(np.unique(ids)) != len(ids)
            or max(ids) >= n
        ):
            raise ValueError("Duplicate or missing origin")
        journal = np.full(n, -1, dtype=np.int64)
        journal[ids] = times
    else:
        row = next(
            v for v in meta["runs"] if v["level"] == level and int(v["seed"]) == SEED
        )
        path = RUNS / row["archive"]
        ref["archive_sha256"] = checksum(path)
        if ref["archive_sha256"] != row["archive_sha256"]:
            raise ValueError("Input mismatch")
        with np.load(path, allow_pickle=False) as j:
            p, r, offers = j["neighbors"], j["reverse"], j["primary_rows"][:, 7]
            journal = j["first_receipts"][0].astype(np.int64)
            journal = np.where(journal == 65535, -1, journal >> 4)
    offered = (offers[:, None] >> np.arange(3)) & 1
    return (
        p.astype(np.int32),
        r.astype(np.int32),
        (offered & offered[p, r]).astype(bool),
        ref,
        journal,
    )


def partition(size, left, right):
    a = sp.csr_matrix((np.ones(len(left), np.int8), (left, right)), shape=(size, size))
    return connected_components(a, directed=False)[1]


def geometry(p, r, offered):
    """Join the corners on the two sides of every non-seam."""
    n = len(p)
    darts = np.arange(3 * n, dtype=np.int32)
    partner = (3 * p + r).ravel()
    if not np.array_equal(partner[partner], darts) or not np.array_equal(
        offered.ravel()[partner], offered.ravel()
    ):
        raise ValueError("Nonreciprocal gateway")
    nxt = (3 * p + (r + 1) % 3).ravel()
    pts = partition(3 * n, darts, nxt)
    sizes = np.bincount(pts)
    if (
        len(sizes) != n // 2 + 2
        or (sizes == 5).sum() != 12
        or np.any((sizes != 5) & (sizes != 6))
    ):
        raise ValueError("Bad native corners")
    side = darts[darts < partner]
    left, right = pts[side], pts[partner[side]]
    a, b = side // 3, partner[side] // 3
    live = offered.ravel()[side]
    adj = sp.csr_matrix(
        (np.ones(live.sum(), np.int8), (a[live], b[live])), shape=(n, n)
    )
    hops = shortest_path(adj, directed=False, indices=0, unweighted=True, method="D")
    member = np.isfinite(hops)
    if not member.sum() > n // 2:
        raise ValueError("Observer 0 is not in the majority component")
    missing = partition(len(sizes), left[~live], right[~live])
    kept = live & member[a]
    cell = partition(len(sizes), left[~kept], right[~kept])
    corners = np.bincount(cell, weights=sizes)
    area = corners / 6
    if len(area) != kept.sum() - member.sum() + 2 or corners.sum() != 3 * n:
        raise ValueError("Merged Euler or mass check failed")
    u, v = cell[left], cell[right]
    active = u != v
    if np.any(active & ~kept):
        raise ValueError("Unidentified endpoints of a non-seam")
    num = int(active.sum())
    row = np.arange(num)
    incidence = sp.csr_matrix(
        (
            np.r_[np.ones(num), -np.ones(num)],
            (np.tile(row, 2), np.r_[u[active], v[active]]),
        ),
        shape=(num, len(area)),
    )
    k = incidence.multiply(1 / np.sqrt(area)).tocsr()
    count = np.bincount(missing)
    relays = sp.csgraph.dijkstra(
        adj,
        directed=False,
        indices=np.unique(np.r_[a[active], b[active]]),
        min_only=True,
        unweighted=True,
    )
    c = int((~live).sum())
    summary = {
        "owners": n,
        "component": int(member.sum()),
        "faces": len(area),
        "live_addresses": num,
        "missing": c,
        "missing_fraction": c / len(side),
        "seams": int(kept.sum()),
        "bridges": int(kept.sum()) - num,
        "no_local_radiation": int((member & (relays > 0)).sum()),
        "max_relay": int(max(relays[member])),
        "max_raw_size": int(count.max()),
        "max_merged_size": int(np.bincount(cell).max()),
        "raw_fifth_per_vertex": sum(int(j) ** 5 for j in count) / len(sizes),
        "largest_corners": int(corners.max()),
    }
    return SimpleNamespace(
        points=pts.reshape(n, 3),
        sizes=sizes,
        cell=cell,
        area=area,
        member=member,
        hops=np.where(member, hops, -1).astype(np.int64),
        k=k,
        matrix=(k.T @ k).tocsr(),
        summary=summary,
    )


def board(level):
    p, r, on, metadata, journal = load(level)
    chart = geometry(p, r, on)
    if not np.array_equal(chart.hops, journal):
        raise ValueError(
            f"Journal mismatch at {np.count_nonzero(chart.hops != journal)} receivers"
        )
    chart.summary.update(metadata)
    return chart


def block(chart, level, face):
    """Develop one native base triangle by distances to the three original corners."""
    size = 4**level
    start = face * size
    triangles = chart.points[start : start + size]
    labels, rows = np.unique(triangles.ravel(), return_inverse=True)
    rows = rows.reshape(-1, 3)
    i, j = rows.ravel(), np.roll(rows, 1, axis=1).ravel()
    graph = sp.csr_matrix((np.ones(len(i)), (i, j)), shape=(len(labels),) * 2)
    tips = np.flatnonzero(chart.sizes[labels] == 5)
    if len(tips) != 3:
        raise ValueError("Not a complete base triangle")
    depth = 2**level
    bary = depth - shortest_path(
        graph, directed=False, indices=tips, method="D", unweighted=True
    )
    if not np.all(bary.sum(axis=0) == depth) or np.any(bary < 0):
        raise ArithmeticError("Inconsistent barycentric readout")
    coords = (bary.T - depth / 3) @ np.array([[0, 0], [1, 0], [0.5, np.sqrt(3) / 2]])
    r2 = np.sum(coords[rows].mean(axis=1) ** 2, axis=1)
    r2[~chart.member[start : start + size]] = np.inf
    if not np.isfinite(r2.min()):
        raise ValueError("No receiver")
    return labels, coords, int(start + np.argmin(r2))


if __name__ == "__main__":
    print(json.dumps([board(j).summary for j in (1, 2, 3, 4, 8)], indent=2))
