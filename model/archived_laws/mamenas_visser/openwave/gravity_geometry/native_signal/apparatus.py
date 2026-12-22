"""Export the native service schedule, source preparations and observer's independent ruler."""

from __future__ import annotations
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path, connected_components
from scipy.spatial.transform import Rotation

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(HERE.parents[5]))
sys.path.insert(0, str(BASE / "expansion_history"))
from formation import (  # noqa: E402
    SEAMS as SEAMS,
    apply_turn,
    deep,
    input_file,
    preparation,
    rotations,
)

AGES = (0, 9, 32)
SRC = (0, 53, 191)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def energy_lines(seam):
    """Return the signed energy eigenlines in the paper's exp(-iH) convention."""
    rotation = rotations(*seam)[8, 0]
    rv = Rotation.from_matrix(rotation).as_rotvec()
    gap = np.linalg.norm(rv)
    axis = rv / gap
    transverse = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
    transverse /= np.linalg.norm(transverse)
    lower = (transverse - 1j * np.cross(axis, transverse)) / np.sqrt(2)
    lines = np.array([lower, axis, lower.conj()])
    for energy, vector in zip((-1, 0, 1), lines, strict=True):
        np.testing.assert_allclose(
            rotation @ vector, np.exp(-1j * energy * gap) * vector, atol=1e-13
        )
    return gap, lines


def join_ends(edges, masks, start, end):
    # The acquisition makes a separate endpoint log for each address. The
    # matching observer gets only its local address and sequence of signs.
    logs = {}
    for edge, (a, b) in enumerate(edges):
        key = masks[start:end, edge].tobytes()
        logs[int(a)] = key
        logs[int(b)] = key
    groups = {}
    for port in sorted(logs, reverse=True):
        groups.setdefault(logs[port], []).append(port)
    links = sorted(sorted(ends) for ends in groups.values() if len(ends) == 2)
    return links, sum(len(v) for v in groups.values() if len(v) != 2)


def read_geometry(edges, cells):
    with np.load(BASE / "expansion_history" / "L2-haar.npz") as z:
        words = z["archival_and_continued_gateway_masks"]
    checks = []
    for lo, hi in ((0, 16), (16, 32), (32, 48), (64, 80)):
        pairs, unmatched = join_ends(edges, words, lo, hi)
        checks.append(
            dict(sweeps=[lo + 1, hi], matched=len(pairs), ambiguous_ports=unmatched)
        )
        assert not unmatched and pairs == sorted(sorted(map(int, e)) for e in edges)
    x, y = (np.array(pairs) // 12).T
    graph = csr_matrix((np.ones(len(x)), (x, y)), shape=(cells, cells))
    return shortest_path(graph, directed=False, unweighted=True).astype("int16"), checks


def material_and_cuts(family):
    f, board, arc, sector, stock, _ = preparation(2, family)
    seq, contacts = deep.schedule(board)
    if family == "deep":
        ref_const = stock.copy()
    else:
        raw = arc["source_amplitudes"].reshape(-1, 2, 3)
        ref_const = raw[np.arange(len(stock)), sector].copy()
        ref_const /= np.linalg.norm(ref_const, axis=1)[:, None]
    from formation import reference, one_shot

    rng = np.random.default_rng(reference.BASE + 102)
    cuts = []
    for n in range(max(AGES) + 1):
        if n in AGES:
            cuts.append(stock.copy())
        if n == max(AGES):
            break
        for group in seq if not n % 2 else [*reversed(seq[:-1]), seq[-1]]:
            for p, q, a, b, idx in group:
                prob = one_shot(stock, sector, a, b)
                signs = rng.random((len(a), 8)) < prob[:, None]
                if n < 16:
                    np.testing.assert_array_equal(
                        np.packbits(signs, axis=1, bitorder="little").ravel(),
                        arc["AB_minus_masks"][n, idx],
                    )
                apply_turn(stock, sector, p, q, a, b, signs.sum(axis=1))
        terminal = rng.random((2, len(sector))) < np.clip(
            1 - abs(np.sum(ref_const.conj() * stock, axis=1)) ** 2, 0, 1
        )
        if n < 16:
            np.testing.assert_array_equal(
                terminal.reshape(2, board.cells, 12) @ (1 << np.arange(12)),
                arc["polarization_click_words"][n],
            )
    return board, sector, cuts, digest(f)


def reach_bounds(board, sector, dist):
    c = board.cells
    size = 12 * c
    edges = np.array(board.seams)
    keep = sector[edges[:, 0]] == sector[edges[:, 1]]
    x, y = edges[keep].T
    adj = csr_matrix((np.ones(len(x)), (x, y)), shape=(size, size))
    _, label = connected_components(adj, directed=False)
    membres = {
        int(i): np.unique(np.flatnonzero(label == i) // 12) for i in np.unique(label)
    }
    touched = [{label[i]} for i in range(size)]
    for a, b in edges:
        touched[a].add(label[b])
        touched[b].add(label[a])
    polar = np.array([dist[i // 12, membres[label[i]]].max() for i in range(size)])
    changed = np.array(
        [max(dist[i // 12, membres[v]].max() for v in touched[i]) for i in range(size)]
    )
    return dict(
        polarization_reach_histogram=np.bincount(polar).tolist(),
        any_single_site_reach_upper_histogram=np.bincount(changed).tolist(),
        permits_12_link_polarization=int((polar >= 12).sum()),
        permits_12_link_sector_change=int((changed >= 12).sum()),
        max_component_cells=max(map(len, membres.values())),
        ports=size,
    )


def export(folder):
    results = [material_and_cuts(f) for f in ("deep", "haar")]
    board = results[0][0]
    cells = board.cells
    seq, num = deep.schedule(board)
    edges = np.array(board.external)
    dist, joins = read_geometry(edges, cells)
    table = np.zeros((144, 9, 2, 3, 3))
    records = np.zeros((num, 3), np.int32)
    for group in seq:
        for p, q, a, b, idx in group:
            table[p * 12 + q] = rotations(p, q)
            records[idx] = np.stack(
                (a, b, np.broadcast_to(p * 12 + q, (len(idx),))), axis=1
            )
    order = np.array(
        [
            np.concatenate([ids for group in groups for *_, ids in group])
            for groups in (seq, [*reversed(seq[:-1]), seq[-1]])
        ],
        dtype="<i4",
    )
    gamma, eig = energy_lines((0, 1))
    with (folder / "board.bin").open("wb") as fd:

        def emit(a, dtype):
            fd.write(np.asarray(a, dtype=dtype).tobytes())

        emit([cells, num], "<i4")
        emit(records, "<i4")
        emit(order, "<i4")
        emit(table, "<f8")
        emit(np.c_[eig.real, eig.imag], "<f8")
        for _, sector, cuts, _ in results:
            emit(sector, "u1")
            for state in cuts:
                emit(np.c_[state.real, state.imag], "<f8")
    info = dict(
        joins=joins,
        diameter=int(dist.max()),
        size=cells,
        edges=len(edges),
        gamma=float(gamma),
        source_seam=[0, 1],
        hashes=[v[-1] for v in results],
        candidate_sha256=json.loads(input_file("protocol.json").read_text())[
            "candidate_sha256"
        ],
        bounds={
            f: reach_bounds(board, entry[1], dist)
            for f, entry in zip(("deep", "haar"), results, strict=True)
        },
    )
    return dist, info
