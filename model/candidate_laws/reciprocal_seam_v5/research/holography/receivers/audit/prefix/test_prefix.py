"""Cross-check the v5 opening load, attendance, first exterior hit and journal byte order."""

import json
import os
import subprocess
import tempfile
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from struct import pack, unpack

import numpy as np
import pytest
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

HERE = Path(__file__).resolve().parent
RECEIPTS = HERE.parents[4] / "cloud/receipts"
CAMPAIGN = "444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b"
LOAD = np.array([0, 1, 1, 1, 1, 1, 2], dtype="u1")


def inventory(path, expected):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == expected
    return json.loads(raw)


def graph(edges, live):
    n = len(edges)
    i, s = np.nonzero(live)
    return csr_matrix((np.ones(len(i)), (i, edges[i, s])), shape=(n, n))


def packet(d, load, port):
    # Explicitly use unpacked fields as hashed in peers.py, in ascending key order.
    return b"".join(
        pack("<QIBB", int(x), int(d[x]), int(load[x]), int(port[x]))
        for x in np.flatnonzero(np.isfinite(d))
    )


def replay(edges, electric, core, load, d, port):
    # Exercise the same binary interface as the large prefix reader. Only
    # membership, in-core loads and signed contact presence are supplied.
    cutoff = np.min(d[:, ~core], axis=1)
    roots = [int(x) for x in np.flatnonzero(d[0] <= 2)[:7]]
    assert roots[0] == 0 and len(roots) == 7
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        out = Path(tmp)
        n = len(core)
        with (out / "prefix.bin").open("wb") as w:
            for i in range(n):
                w.write(pack("<IBB", i, int(core[i]), load[i] if core[i] else 0))
        edges.astype("<u4").tofile(out / "neighbors.u32")
        np.pad(electric.astype("i1"), ((0, 0), (0, 5))).tofile(out / "electric.i8")
        exe = out / "trial"
        subprocess.run(
            [
                "c++",
                "-O2",
                "-Wall",
                "-Wextra",
                "-Werror",
                "-std=c++17",
                str(HERE.parents[1] / "prefix.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        raw = subprocess.check_output(
            [str(exe), tmp, str(n), *map(str, roots)], stderr=subprocess.PIPE
        )
    buf = BytesIO(raw)
    mask = np.zeros(n, int)
    counts = []
    for j, k in enumerate(roots):
        start, m, last, cut, *_ = unpack("<8I", buf.read(32))
        assert start == k and cut == cutoff[k]
        dist = d[k].copy()
        dist[dist >= cut] = np.inf
        finite = np.isfinite(dist)
        mask[finite] |= 1 << j
        assert last == np.max(dist[finite])
        expected = packet(dist, load, port[k])
        assert 14 * m == len(expected) and buf.read(14 * m) == expected
        counts.append(m)
    assert np.array_equal(
        unpack("<128I", buf.read(512)), np.bincount(mask, minlength=128)
    )
    assert np.array_equal(np.frombuffer(buf.read(), "<u4"), np.flatnonzero(mask == 127))
    return {"roots": roots, "counts": counts, "intersection": int(np.sum(mask == 127))}


def audit(folder):
    campaign = inventory(RECEIPTS / "campaign.json", CAMPAIGN)
    pin = campaign["runs"]["level3"]["sha256"]
    doc = inventory(RECEIPTS / "level3/manifest.json", pin)
    name = "level3/level3-seed2026120113.npz"
    file = folder / name
    assert sha256(file.read_bytes()).hexdigest() == doc["files"][name]["sha256"]
    with np.load(file, allow_pickle=False) as archive:
        edges = archive["neighbors"]
        back = archive["reverse"]
        electric = archive["electric"][:, :3].astype(int)
        visits = archive["visits"]
        terminal = LOAD[visits[:, 1]]
        load = LOAD[visits[:, 0]]
        booked = archive["primary_rows"]
        expected = archive["first_receipts"]
    n = len(load)
    active = electric != -128
    assert np.array_equal(edges[edges, back], np.arange(n)[:, None] + np.zeros((1, 3)))
    assert np.array_equal(active, active[edges, back])
    assert np.all((~active) | (electric + electric[edges, back] == 0))
    assert np.array_equal(load, booked[:, 0])
    assert np.array_equal(active, booked[:, 4:7] >> 4 != 3)
    assert np.array_equal(active, visits[:, 2:5] != 255)
    isolated = np.flatnonzero(~active.any(axis=1))
    assert len(isolated) == 2
    d = shortest_path(graph(edges, active), unweighted=True, method="D")
    port = np.full((n, n), 3, dtype="u1")
    for i in range(n):
        for s in (2, 1, 0):
            if active[i, s]:
                use = np.isfinite(d[i]) & (d[i] == d[edges[i, s]] + 1)
                port[i, use] = s
    visible = np.isfinite(d)
    generated = (
        (np.where(visible, d, 0).astype(np.uint16) << 4) + (load[None, :] << 2) + port
    )
    generated[~visible] = 65535
    assert np.array_equal(generated, expected)
    assert np.all(visible[isolated].sum(axis=1) == 1)
    record = packet(d[0], load, port[0])
    digest = sha256(record).hexdigest()
    assert digest == doc["journal"]["raw_origin_rows_sha256"]
    assert len(record) == 14 * doc["journal"]["origin_count"]
    assert sha256(packet(d[0], terminal, port[0])).hexdigest() != digest
    assert sha256(packet(d[0], port[0], load)).hexdigest() != digest
    # Independent cut. Within eight native edges, predict the strict prefix
    # without any halo stock or journal values. Keep only the existence of an exit.
    native = shortest_path(
        graph(edges, np.ones_like(active)), unweighted=True, indices=0
    )
    core = native <= 8
    inside = active & core[:, None] & core[edges]
    exterior = active & core[:, None] & ~core[edges]
    depth = shortest_path(graph(edges, inside), unweighted=True, indices=0)
    cutoff = int(np.min(depth[exterior.any(axis=1)])) + 1
    assert cutoff == int(np.min(d[0, ~core]))
    assert np.array_equal(depth < cutoff, d[0] < cutoff)
    assert np.array_equal(depth[depth < cutoff], d[0, d[0] < cutoff])
    assert np.any((d[0] == cutoff) & ~core)
    # A zero increment still counts as an attended visit.
    only_nonzero = shortest_path(
        graph(edges, active & (electric != 0)), unweighted=True, indices=0
    )
    early = int(np.count_nonzero(depth < cutoff))
    assert np.count_nonzero(only_nonzero < cutoff) < early
    return {
        "level3": pin,
        "receiver0": digest,
        "memberships": int(visible.sum()),
        "isolated": isolated.tolist(),
        "terminal_changes": int(np.sum((load != terminal) & visible[0])),
        "core": int(core.sum()),
        "attended_exits": int(exterior.sum()),
        "cutoff": cutoff,
        "prefix": early,
        "nonzero_only": int(np.count_nonzero(only_nonzero < cutoff)),
        "kernel": replay(edges, electric, core, load, d, port),
    }


@pytest.mark.skipif(
    "OPH_V5_OBSERVATIONS" not in os.environ, reason="needs Level 3 mounted release"
)
def test_opening_and_cut():
    print(audit(Path(os.environ["OPH_V5_OBSERVATIONS"])))
