"""Causal reach on stratified samples of the two largest recorded formations."""

import argparse
import hashlib
import json
from collections import deque
from functools import lru_cache
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from apparatus import HERE, SEAMS, digest
from formation import USB, mv
from predict import archive_json
from model.experiments.mamenas_visser_formation.geometry import neighbors
from model.experiments.mamenas_visser_formation.reader import peer

BLOCK = 16384


def follow_outside(cfg, level, g, raw, start, local_ports, active):
    """Close every material component touching an ambiguous source, including off-block neighbors."""
    incidence = [
        [b if a == p else a for a, b in SEAMS if a == p or b == p] for p in range(12)
    ]

    @lru_cache(maxsize=None)
    def cell_data(c):
        word = int(raw[c, 0]) + 256 * int(raw[c, 1])
        return word, tuple(map(int, g[c]))

    @lru_cache(maxsize=None)
    def partners(port):
        c, p = divmod(port, 12)
        _, gates = cell_data(c)
        ends = [12 * c + q for q in incidence[p]]
        for j, b in enumerate(gates):
            if b % 16 == p and active[p, b // 16]:
                v, k = peer(cfg, level, c, j)
                assert cell_data(v)[1][k] == 16 * p + (b // 16)
                ends.append(12 * v + b // 16)
        return tuple(ends)

    def sector_of(port):
        c, p = divmod(port, 12)
        return (cell_data(c)[0] >> p) & 1

    membership = {}

    def component(port):
        if port not in membership:
            s = sector_of(port)
            seen = {port}
            todo = [port]
            while todo:
                for v in partners(todo.pop()):
                    if v not in seen and sector_of(v) == s:
                        seen.add(v)
                        todo.append(v)
            cells = frozenset(i // 12 for i in seen)
            for i in seen:
                membership[i] = cells
        return membership[port]

    @lru_cache(maxsize=None)
    def within_eleven(cell):
        seen = {cell}
        frontier = [cell]
        for _ in range(11):
            nxt = (
                set(
                    v
                    for u in frontier
                    for v, _ in (peer(cfg, level, u, j) for j in range(3))
                )
                - seen
            )
            seen.update(nxt)
            frontier = nxt
        return seen

    survivors = []
    for val in local_ports:
        root = 12 * start + int(val)
        cell = root // 12
        far = set()
        for neighbor in (root, *partners(root)):
            cells = component(neighbor)
            if len(cells) >= 12:
                far.update(cells - within_eleven(cell))
        if far:
            survivors.append([root, min(far)])
    return survivors, max((len(cells) for cells in membership.values()), default=0)


def survey(level):
    cfg = archive_json("protocol.json")
    size = 20 * 4**level
    root = (
        np.array(cfg["root_neighbor"], np.int32),
        np.array(cfg["root_reciprocal_slot"], np.uint8),
    )
    rng = np.random.default_rng(202611291823 + level)
    g = np.memmap(USB / f"L{level}.gates", mode="r", dtype=np.uint8, shape=(size, 3))
    r = np.memmap(USB / f"L{level}.internal", mode="r", dtype=np.uint8, shape=(size, 9))
    manifest = json.loads((USB / "manifest.json").read_text())["files"]
    for name, v in ((f"L{level}.gates", g), (f"L{level}.internal", r)):
        assert v.nbytes == manifest[name]["bytes"]
    v0, v1 = mv.port_vectors()
    active = np.any(v0[:, None] + v0[None, :] != 0, axis=2) | np.any(
        v1[:, None] + v1[None, :] != 0, axis=2
    )
    ix = np.arange(BLOCK)
    cell = np.broadcast_to(ix[:, None], (BLOCK, 3))
    inside = (12 * ix[:, None, None] + np.array(SEAMS, np.int32)).reshape(-1, 2)
    fingerprints = hashlib.sha256()
    rows = []
    pairs = []
    stratum = 4 ** (level - 1)
    for k in range(80):
        start = k * stratum + int(rng.integers(stratum // BLOCK)) * BLOCK
        end = start + BLOCK
        gate = np.asarray(g[start:end]).copy()
        raw = np.asarray(r[start:end]).copy()
        fingerprints.update(start.to_bytes(8, "little"))
        fingerprints.update(gate.tobytes())
        fingerprints.update(raw.tobytes())
        words = raw[:, 0].astype(int) + 256 * raw[:, 1].astype(int)
        sector = ((words[:, None] >> np.arange(12)) & 1).ravel()
        nb, recip = neighbors(root, level, start, end)
        nb = nb.astype(np.int64) - start
        both = (nb >= 0) & (nb < BLOCK)
        p = gate & 15
        q = gate >> 4
        assert np.array_equal(gate[nb[both], recip[both]], (q + (p << 4))[both])
        live = active[p, q]
        take = both & (cell < nb) & live
        outward = np.c_[(12 * cell + p)[take], (12 * nb + q)[take]].astype(np.int32)
        all_dirs = np.r_[inside, outward]
        a, b = all_dirs.T
        same = sector[a] == sector[b]
        n, labs = connected_components(
            coo_matrix(
                (np.ones(same.sum(), np.int8), (a[same], b[same])),
                shape=(12 * BLOCK, 12 * BLOCK),
            ).tocsr(),
            directed=False,
        )
        pids = np.arange(len(labs))
        keys = np.unique(labs.astype(np.int64) * BLOCK + pids // 12)
        sizes = np.bincount(keys // BLOCK, minlength=n)
        unknown = np.zeros(n, bool)
        open_ports = (12 * cell + p)[~both & live]
        unknown[labs[open_ports]] = True
        maybe = ((sizes >= 12) | unknown)[labs]
        # A changed sector can excite any of its native neighbors. Expose
        # outside-block ports conservatively, and close the remaining cuts.
        near = maybe.copy()
        np.logical_or.at(near, a, maybe[b])
        np.logical_or.at(near, b, maybe[a])
        near[open_ports] = True
        closed_big = np.flatnonzero((sizes >= 12) & ~unknown)
        for label in np.flatnonzero(sizes >= 13):
            group_ports = pids[labs == label]
            cells = np.unique(group_ports // 12) + start
            for src in cells:
                depth = {int(src): 0}
                todo = deque([int(src)])
                while todo:
                    u = todo.popleft()
                    if depth[u] >= 11:
                        continue
                    for slot in range(3):
                        v, _ = peer(cfg, level, u, slot)
                        if v not in depth:
                            depth[v] = depth[u] + 1
                            todo.append(v)
                ds = [int(v) for v in cells if int(v) not in depth]
                if ds:
                    pairs.append(
                        dict(
                            block=k,
                            source=int(src),
                            target=ds[0],
                            minimum_separation=12,
                        )
                    )
                    break
        rem, outside_size = follow_outside(cfg, level, g, r, start, pids[near], active)
        rows.append(
            dict(
                first_cell=start,
                ports=len(labs),
                possible_after_following_complete_components=rem,
                unknown_boundary_components=int(unknown.sum()),
                largest_local_cells=int(sizes.max()),
                max_incident_component_cells=max(int(sizes.max()), outside_size),
                large_sealed_components=len(closed_big),
                excluded_within_sector_by_size=int((~maybe).sum()),
                excluded_any_one_port_by_size=int((~near).sum()),
                unresolved_any_one_port=int(near.sum()),
            )
        )
    return dict(
        level=level,
        sampled_cells=80 * BLOCK,
        sampled_ports=80 * 12 * BLOCK,
        blocks=rows,
        witness_pairs=pairs,
        max_incident_component_cells=max(
            x["max_incident_component_cells"] for x in rows
        ),
        final_shared_sign_distance_upper=1
        + max(x["max_incident_component_cells"] for x in rows),
        excluded_after_following_components=sum(
            x["ports"] - len(x["possible_after_following_complete_components"])
            for x in rows
        ),
        excluded_any_one_port=sum(x["excluded_any_one_port_by_size"] for x in rows),
        unresolved_any_one_port=sum(x["unresolved_any_one_port"] for x in rows),
        sampled_sha256=fingerprints.hexdigest(),
        archive_sha256={
            s: manifest[f"L{level}.{s}"]["sha256"] for s in ("gates", "internal")
        },
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    info = dict(
        design_sha256=digest(HERE / "DEEP_CUT.md"),
        screens=[survey(lvl) for lvl in (12, 13)],
    )
    path = HERE / "deep_cut.json"
    if cli.parse_args().write:
        path.write_text(json.dumps(info, indent=2) + "\n")
    else:
        assert info == json.loads(path.read_text())
    for s in info["screens"]:
        print(
            s["level"],
            s["sampled_ports"],
            s["excluded_any_one_port"],
            s["unresolved_any_one_port"],
            s["excluded_after_following_components"],
        )
