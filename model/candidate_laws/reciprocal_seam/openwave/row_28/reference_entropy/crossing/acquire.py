"""Split the registered signed panel by settled receiver before looking at hits."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_28.charge_routes import (
    measure as routes,
)
from model.candidate_laws.reciprocal_seam.openwave.row_28.reference_entropy import (
    measure as opening,
)

HERE = Path(__file__).resolve().parent


def bins(a):
    chart, trial, blade, _, corr = a.T
    flat = ((chart.astype(int) - 30) * 24 + trial - 1) * 24 + blade
    return np.stack(
        [
            np.bincount(flat, weights=w, minlength=1152).astype(int)
            for w in (None, corr)
        ],
        axis=-1,
    ).reshape(2, 24, 24, 2)


def booked(folder, trials=None):
    manifest = routes.authenticate(folder)
    assert folder.name == "level202-r7904"
    expected, _ = opening.counts()
    n = manifest["owners"]
    files = {}

    def raw(name, dtype, width):
        path = folder / "material" / name
        meta = manifest["files"][folder.name + "/material/" + name]
        x = np.memmap(path, mode="r", dtype=dtype, shape=(n, width))
        assert x.nbytes == meta["bytes"] == path.stat().st_size
        h = sha256()
        for i in range(0, n, 1 << 19):
            h.update(x[i : i + (1 << 19)])
        assert h.hexdigest() == meta["sha256"]
        files[name] = h.hexdigest()
        return x

    core = raw("core-mask.u8", "u1", 1)[:, 0].copy()
    assert core.sum() == manifest["reporting_owners"]
    rows = raw("rows.u8", "u1", 48)
    # One pass in bounded batches, including the receiver's *settled* load.
    loads = np.empty(n, dtype="u1")
    held = []
    for i in range(0, n, 1 << 19):
        r = rows[i : i + (1 << 19)]
        loads[i : i + len(r)] = r[:, 1]
        ids = np.flatnonzero(
            (core[i : i + len(r)] == 1)
            & (r[:, 22] == 1)
            & (r[:, 2] == 1)
            & (
                ((r[:, 29] >= 1) & (r[:, 29] <= 24))
                if trials is None
                else ((r[:, 24] == 30) & np.isin(r[:, 29], trials))
            )
        )
        assert np.all(r[ids, 47] == 1)
        held.append(np.column_stack((i + ids, r[ids, 23:25], r[ids, 29:33])))
    a = np.concatenate(held)
    u, slot = a[:, :2].T
    if trials is None:
        assert np.array_equal(bins(a[:, 2:]), expected[..., [0, 2]])
    peers = raw("neighbors.u32", "<u4", 3)
    v = peers[u, slot]
    assert np.unique(v).size == len(v)
    # The receiver contributes a one-dimensional stock at load zero or two.
    ok = (loads[v] != 1) & (core[v] == 1)
    u, v, slot, a = u[ok], v[ok], slot[ok], a[ok, 2:]
    assert np.all((loads[v] == 0) | (loads[v] == 2))
    electric = raw("electric.i8", "i1", 8)
    s, t = electric[u], electric[v]
    assert np.all(s[:, 7] == slot) and np.all((t[:, 7] >= 0) & (t[:, 7] < 3))
    assert np.all(peers[v, t[:, 7]] == u)
    assert np.all(s[:, 3:5] == -t[:, 3:5]) and np.all(s[:, 4] == 0)
    assert np.all(t[:, 6] == np.where(loads[v] == 0, 0, -3))
    q = t[:, 3] - t[:, 4] + t[:, 6]
    assert np.all(q == s[:, 6]) and np.all(np.isin(q, [1, 0, -3]))
    assert np.all((s[:, 5] == s[:, 6]) & (t[:, 5] == t[:, 6]))
    keys = raw("keys.u64", "<u8", 1)[:, 0]
    return manifest, files, keys, loads, u, v, s, t, a, q, ok


def acquire(folder):
    manifest, files, keys, loads, u, v, s, t, a, q, ok = booked(folder)
    records = {}
    for load in (0, 2):
        sel = loads[v] == load
        h = sha256()
        h.update(np.column_stack((keys[u[sel]], keys[v[sel]])).astype("<u8"))
        h.update(np.column_stack((a[sel], s[sel], t[sel])).astype("i1"))
        idx = np.flatnonzero(sel)
        closest = idx[np.argmin(abs(keys[u[idx]].astype(int) - routes.HOME))]
        records[str(load)] = dict(
            trials=int(sel.sum()),
            rows_digest=h.hexdigest(),
            charge_counts=[int((q[sel] == c).sum()) for c in (1, 0, -3)],
            example=dict(
                source=int(keys[u[closest]]),
                receiver=int(keys[v[closest]]),
                terminal=a[closest].tolist(),
                left=s[closest].tolist(),
                right=t[closest].tolist(),
            ),
            counts=bins(a[sel]).reshape(-1, 2).tolist(),
        )
    return dict(
        release=manifest["release"],
        manifest_sha256=opening.MANIFEST,
        files=files,
        all_signed=len(ok),
        excluded_single_or_halo=int((~ok).sum()),
        by_receiver_load=records,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    print(json.dumps(acquire(p.parse_args().folder), separators=(",", ":")))
