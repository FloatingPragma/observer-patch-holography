"""Delivered Thread fork audit, comparing long minus short and short minus shortfar."""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from ...chime import sphere
from ...unison_loom.connection import Mesh
from .. import law
from ..one_write import settle as s

A = 397
AT = 54  # write 55, zero based


def receive(root, key, row):
    path = root / key
    assert {f: s.digest(path / f) for f in s.run.booking.FILES} == row["files"]
    with np.load(path / "pass.npz") as t, np.load(path / "versions.npz") as b:
        sample = json.loads((path / "home.json").read_bytes()), dict(t), dict(b)
    law.audit(*sample)
    info, tape, sign, seal = law.deliver(*sample, A)
    alt, twin, other, remote = law.deliver(*sample, 440)
    assert "seed" not in info and alt == info and info["passes"] == row["writes"]
    assert (
        seal["active_sha256"]
        == remote["active_sha256"]
        == row["seals"][0]["active_sha256"]
    )
    equal = np.testing.assert_array_equal
    equal(sign, other)
    for name in tape:
        equal(tape[name], twin[name], strict=True)
    del sample, twin, other
    mesh = Mesh(info)
    i, j = mesh.ends.T
    words = sphere._codes(info).reshape(len(info["faces"]), -1, 3).transpose(1, 0, 2)

    def side(a, b):
        mask = tape["lab"][:, a] == b[None, :, None]
        assert np.all(mask.sum(2) == 1)
        w = words[:, a][mask].reshape(len(words), -1)
        return (w // 3 % 3).astype(np.int8) - (w // 27)

    gain = side(i, j)
    equal(gain, -side(j, i))
    return (
        info,
        dict(**tape, hand=sign, word=words, gain=gain, load=words[:, :, -1] // 3 % 3),
        [seal, remote],
    )


def incidence(mesh):
    b = np.zeros((mesh.size, len(mesh.ends)), np.int8)
    for sites, idx, back in mesh.rings:
        b[sites[:, None], idx] = np.where(back, -1, 1)
    # Traversal orientation is local to each corner. Rows are closed cycles.
    i, j = mesh.ends.T
    boundary = np.eye(max(j) + 1, dtype=np.int8)
    assert not (csr_matrix(b) @ csr_matrix(boundary[i] - boundary[j])).nnz
    assert np.all(abs(b).sum(0) == 2)
    return csr_matrix(b)


def first(x, y):
    n = min(len(x), len(y))
    where = np.flatnonzero((x[:n] != y[:n]).reshape(n, -1).any(1))
    return int(where[0] + 1) if len(where) else None


def compare(info, left, right):
    mesh = Mesh(info)
    b = incidence(mesh)
    corners = info["faces"][A]
    edges = np.flatnonzero((mesh.ends == A).any(1))
    local = {
        k: corners
        if k == "rate"
        else edges
        if k in ("lo", "hi", "close", "gain")
        else [A]
        for k in left
    }
    again = {k: first(left[k][AT + 1 :], right[k][AT + 1 :]) for k in left}
    again = {k: x + AT + 1 if x else None for k, x in again.items()}
    here = {k: first(left[k][:, ids], right[k][:, ids]) for k, ids in local.items()}
    end = again["gain"] - 1
    assert end >= 57
    cut = slice(AT, end)

    def diff(k):
        return left[k][cut] - right[k][cut]

    j = diff("gain")
    sources = np.flatnonzero(j[0])
    assert len(sources) == 6 and not j[1:].any()
    spin = b @ j[0]
    center = int(np.argmax(abs(spin)))
    np.testing.assert_array_equal(
        b.getrow(center).toarray()[0] * int(np.sign(spin[center])), j[0]
    )
    assert np.array_equal(left["load"][cut], right["load"][cut])
    np.testing.assert_array_equal(left["lab"][AT], right["lab"][AT])
    x, y = left["lo"][AT].copy(), left["hi"][AT].copy()
    x[906], y[906] = y[906], x[906]
    assert list(mesh.ends[906]) == [394, 441]
    for k, q in [("lo", x), ("hi", y)]:
        np.testing.assert_array_equal(q, right[k][AT])
    r, c = diff("rate"), diff("close")
    # Both trials use the same meter draws. Central force uses imaginary
    # traces only. Work entirely in measured differences, no link evolution.
    psi = (2 * r[:, :, 1] - 3 * r[:, :, 3]) / 5
    wt = 6 / np.asarray(abs(b).sum(axis=1)).ravel()
    expected = -((psi * wt) @ b) / 3
    residual = np.diff(c, prepend=np.zeros_like(c[:1]), axis=0) - j - expected
    support = np.zeros(b.shape[0], bool)
    active = j[0] != 0
    counts = []
    for t in range(len(j)):
        touched = (abs(b).T @ support.astype(int)) > 0
        active |= touched
        assert not np.any(r[t, ~support]) and not np.any(c[t, ~active])
        counts.append(
            [
                t + 55,
                int(support.sum()),
                int(np.any(r[t] != 0, 1).sum()),
                int(active.sum()),
                int((c[t] != 0).sum()),
            ]
        )
        support = (abs(b) @ active.astype(int)) > 0
    errors = dict(
        force=np.abs(residual).max(),
        opening=np.abs((diff("lo")[1:] + diff("hi")[1:]) / 2 - c[:-1]).max(),
        contrast=np.abs(diff("lo")[1:] - diff("hi")[1:]).max(),
    )
    assert max(errors.values()) < 1e-9
    (nonlocal_site,) = [v for v in corners if spin[v] == 0]
    assert nonlocal_site == 491 and np.linalg.norm(r[2, 491]) > 1e-7
    # What would a force rule omitting this one new ring miss at A?
    from_new = -psi[2, 491] * wt[491] * b[491, edges].toarray().ravel() / 3
    direct = dict(
        edges=mesh.ends[sources].tolist(),
        lower_gain=j[0, sources].tolist(),
        center=center,
        circulation=[[int(i), int(spin[i])] for i in np.flatnonzero(spin)],
    )

    def sparse(x):
        return {
            str(i): x[i].tolist()
            for i in np.flatnonzero(np.any(x.reshape(len(x), -1) != 0, axis=1))
        }

    # Withhold the local close. Its forecast needs only the two corner
    # reports on each seam, its own preceding close and its reported gain.
    local_b = b[corners, :][:, edges].toarray()
    assert np.all(abs(local_b).sum(0) == 2)
    local_b = local_b * wt[corners, None]
    np.testing.assert_allclose(
        np.diff(c[:3, edges], axis=0),
        -psi[1:3, corners] @ local_b / 3,
        atol=1e-12,
        rtol=0,
    )
    return dict(
        kick=direct,
        changes={
            str(t + 55): dict(gain=sparse(j[t]), rate=sparse(r[t]), close=sparse(c[t]))
            for t in range(3)
        },
        first_after_55=again,
        first_at_397=here,
        counts=counts,
        errors=errors,
        local=dict(
            corners=corners,
            edges=edges.tolist(),
            weighted_orientation=local_b.tolist(),
            rate=r[:3, corners].tolist(),
            closing=c[:3, edges].tolist(),
            force491=from_new.tolist(),
        ),
    )


def report(root):
    h = s.digest(root / "manifest.json")
    assert s.digest(s.HERE / "fork.json") == h
    data = json.loads((root / "manifest.json").read_bytes())
    assert s.digest(s.HERE / "FORK_PLAN.md") == data["fork"]
    seals = {}

    def load(name):
        key = "L3-1643001-" + name
        info, part, seals[name] = receive(root, key, data["cases"][key])
        return info, part

    info, long = load("meter")
    alt, short = load("short")
    for k in ("initial_loads", "ballots", "neighbors", "faces"):
        assert alt[k] == info[k]
    for k in long:
        np.testing.assert_array_equal(long[k][:AT], short[k][:AT])
    result = compare(info, long, short)
    del long
    check, control = load("shortfar")
    assert alt == check
    pair = Mesh(check).ends
    (e,) = np.flatnonzero((pair == [392, 440]).all(axis=1))
    blank = {}
    for k, x in short.items():
        if k in ("lo", "hi"):
            x = x.copy()
            x[AT, e] = short["hi" if k == "lo" else "lo"][AT, e]
        blank[k] = first(x, control[k])
    assert all(v is None for k, v in blank.items() if k != "hand")
    changed = np.argwhere(short["hand"] != control["hand"])
    assert len(changed) > 0
    return dict(
        manifest=h,
        seals=seals,
        blank_without_swap=blank,
        blank_first_homes=changed[changed[:, 0] == changed[0, 0], 1].tolist(),
        **result,
    )


if __name__ == "__main__":
    print(json.dumps(report(Path(sys.argv[1])), indent=1, allow_nan=False))
