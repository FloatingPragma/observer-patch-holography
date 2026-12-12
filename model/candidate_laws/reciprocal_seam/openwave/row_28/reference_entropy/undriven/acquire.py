"""One fixed camera boundary, checked in both Level 202 truncations."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_28.charge_routes import (
    measure as routes,
)

HERE = Path(__file__).resolve().parent


def survey(folder, inside=None):
    manifest = routes.authenticate(folder)
    n = manifest["owners"]
    files = {}

    def load(name, dtype, width):
        path = folder / "material" / name
        x = np.memmap(path, dtype=dtype, mode="r", shape=(n, width))
        item = manifest["files"][folder.name + "/material/" + name]
        assert path.stat().st_size == item["bytes"] == x.nbytes
        h = sha256()
        for start in range(0, n, 1 << 19):
            h.update(x[start : start + (1 << 19)])
        assert h.hexdigest() == item["sha256"]
        files[name] = h.hexdigest()
        return x

    keys = load("keys.u64", "<u8", 1)[:, 0]
    core = load("core-mask.u8", "u1", 1)[:, 0]
    assert np.sum(core) == manifest["reporting_owners"] and np.all(keys[:-1] < keys[1:])
    if inside is None:
        inside = keys[core == 1]
    ix = np.searchsorted(keys, inside)
    assert np.all(keys[ix] == inside) and np.all(core[ix] == 1)
    keep = np.zeros(n + 1, dtype=bool)
    keep[ix] = True
    peers = load("neighbors.u32", "<u4", 3)
    rows = load("rows.u8", "u1", 48)
    el = load("electric.i8", "i1", 8)
    # Every outgoing slot, even when its primary service abstained.
    a = peers[ix]
    assert np.all(a < n)
    loc, slot = np.nonzero(~keep[a])
    u, v = ix[loc], a[loc, slot]
    if folder.name == "level202-r7904":
        assert np.all(core[v] == 1)
    assert np.all((peers[v] == u[:, None]).sum(axis=1) == 1)
    back = (peers[v] == u[:, None]).argmax(axis=1)
    assert np.all(rows[ix, 47] == 1)
    left, right = rows[u, 4 + slot], rows[v, 4 + back]
    status = left >> 4
    assert np.all(status == right >> 4) and np.all(np.isin(status, [0, 1, 3]))
    assert np.all((left & 3) == (right >> 2) & 3) and np.all(
        (right & 3) == (left >> 2) & 3
    )
    indep = (rows[u, 2] == 2) & (rows[u, 3] == slot)
    assert np.array_equal(indep, status == 1)
    assert np.array_equal(indep, (rows[v, 2] == 2) & (rows[v, 3] == back))
    assert np.all(el[u[status == 0], slot[status == 0]] == 0)
    assert np.all(el[u[status == 3], slot[status == 3]] == -128)
    assert np.all(el[v[status == 3], back[status == 3]] == -128)
    ok = status != 3
    assert np.all(el[u[ok], slot[ok]] == -el[v[ok], back[ok]])
    # The numerical positions of slots and keys are part of the boundary record.
    boundary = np.column_stack(
        (keys[u], keys[v], slot, back, left, right, el[u, slot], el[v, back])
    ).astype("<i8")
    x, y = u[indep], v[indep]
    pairs = np.column_stack(
        (
            keys[x],
            keys[y],
            rows[x, 0],
            rows[y, 0],
            el[x, 6],
            el[y, 6],
            el[x, slot[indep]],
            el[y, back[indep]],
        )
    ).astype("<i8")
    endpoints = int(np.count_nonzero(rows[ix, 2] == 2))
    single = int(np.count_nonzero(rows[ix, 2] == 1))
    assert single == np.count_nonzero(rows[ix, 0] == 1)
    assert endpoints == np.count_nonzero(rows[ix, 1] == 1) - single
    assert (endpoints - len(x)) % 2 == 0
    data = dict(
        owners=len(ix),
        original_singles=single,
        strict_endpoints=endpoints,
        interior_births=(endpoints - len(x)) // 2,
        boundary_status=np.bincount(status, minlength=4).tolist(),
        membership_sha256=sha256(inside.astype("<u8")).hexdigest(),
        boundary_sha256=sha256(boundary).hexdigest(),
        strict=pairs.tolist(),
    )
    return inside, files, data


def acquire(root):
    first, second = "level202-r3000", "level202-r7904"
    inside, small, a = survey(root / first)
    _, large, b = survey(root / second, inside)
    assert a == b
    return dict(
        release=routes.RELEASE,
        manifests={k: routes.LEVELS[k] for k in (first, second)},
        files={first: small, second: large},
        cut=a,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("archive", type=Path)
    print(json.dumps(acquire(p.parse_args().archive), separators=(",", ":")))
