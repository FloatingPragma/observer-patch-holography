"""A stationary six-holder source and three independent signal responses."""

import json
from math import log
from pathlib import Path

import numpy as np
from . import shared_relays as relays, shell_signs, stress_balance

OUT = Path(__file__).with_suffix(".json")
UNIT = shell_signs.UNIT
pack = shell_signs.pack
PATH = (288, 291, 290, 481, 483, 480)
RING = (0, 1, 3, 5, 4, 2)
EYE = np.eye(6)
dif = np.diff(EYE, axis=0)
P = dif[:, :, None] * dif[:, None, :] / 2
T = EYE - (1 + 1j) * P
A, B = (EYE - (1 + 1j) * P[h::2].sum(0) for h in [1, 0])
# Signed holder coordinates in half-link units. Only used after the local checks.
X = np.arange(-5, 6, 2)
RADII = np.arange(1, 4)
COUNTS = 6 * np.maximum(0, (2 * RADII[:, None]) ** 2 - X**2) // RADII[:, None]


def chart():
    # Reuse the full exterior divergence and archive verification, now with
    # 288 participating in the release. Re-read the additional priority.
    d = relays.preparation(4)
    source = relays.source
    manifest = source.RUNS / "manifest.json"
    row = next(
        x
        for x in json.loads(manifest.read_bytes())["runs"]
        if x["level"] == 4 and x["seed"] == source.SEED
    )
    assert d["positive"] == sorted(PATH) and d["holders"] == list(PATH[1:])
    with np.load(source.RUNS / row["archive"]) as z:
        r = z["primary_rows"]
        ports, _ = source.native_inputs(z["neighbors"], z["reverse"], r)
        ranks = np.ascontiguousarray(r[:, 8:14]).view("<u2")
    priority = {(i, j): int(ranks[i, k]) for i, row in enumerate(ports) for k, j in row}
    assert {a for i, a in priority if i == 288} == {291}
    assert priority[288, 291] == priority[291, 288] == 22
    assert relays.POTENTIAL[4][288] - relays.POTENTIAL[4][291] == 1
    d.update(
        holders=list(PATH),
        priorities=[22] + d["priorities"],
        bridges=[True] + d["bridges"],
        field=[1] + d["field"],
        release=source.RELEASE,
        seed=source.SEED,
        run_index_sha256=source.digest(manifest),
    )
    return d


def launches():
    # Uniformly choose a pair at distance k around the preparation ring.
    yield "dephased", EYE / 6
    for k, name in enumerate(("outer", "middle", "inner"), 1):
        pairs = [(i, RING[(j + k) % 6]) for j, i in enumerate(RING)]
        x = sum(np.outer(EYE[i] - EYE[j], EYE[i] - EYE[j]) for i, j in pairs) / 12
        yield name, x
    yield "even_inner", (EYE + EYE[::-1]) / 6


def scores(rho, h=1):
    p = np.einsum("ijk,kj->i", P, rho).real
    q = [2 * p[0]]
    analysed = []
    for j in range(1, 5):
        a = j - (j - h) % 2
        b = 2 * j - 1 - a
        b_odd = np.trace(P[b] @ T[a] @ rho @ T[a].conj().T).real
        q.append(p[a] + 2 * b_odd)
        analysed.append(b_odd)
    q = np.array(q + [2 * p[-1]])
    _, flux, force, active = stress_balance.step(q, p, h)
    return q, flux, (force[:-1] + force[1:]) / 2, active, np.array(analysed)


GRID = np.arange(729).reshape((3,) * 6)
SWAP = [GRID.swapaxes(j, j + 1).ravel() for j in range(5)]
ROWS = [np.moveaxis(GRID, j, 0).reshape(3, -1) for j in range(6)]


def tag(i, j, early=0):
    """Effect of (3/2)(tag-blank) averaged over the twelve rays. Full live circuit."""
    paths = np.zeros((729, 3, 6), complex)
    ids = 3 ** np.arange(5, -1, -1)
    for col in range(3):
        words = ids.copy()
        words[i] = 0
        paths[words + col * ids[i], col, range(6)] = 1
    for k in range(abs(i - j) - early):
        for e in range((i - int(i > j) + k) % 2, 5, 2):
            paths = (paths + 1j * paths[SWAP[e]]) / (1 + 1j)
    traced = sum(paths[rows, t] for t, rows in enumerate(ROWS[j]))
    overlap = traced.conj().T @ traced
    # Replacing i discards the initial stock. The old-colour alternatives
    # at i are orthogonal even if the subsequent signals coincide.
    overlap[i, :i] = overlap[i, i + 1 :] = 0
    overlap[:i, i] = overlap[i + 1 :, i] = 0
    return (overlap - EYE) / 8


def signal_grid():
    return np.array(
        [[tag(i, j) if i != j else EYE for j in range(6)] for i in range(6)]
    )


def recover(delta):
    # Use 290,481,483 -> 288 only. All gains are differences from dephased.
    a, b, c = delta
    return np.array(
        [8 * a / 3, -8 * a / 3 + 32 * b / 9, 8 * a / 7 - 64 * b / 21 + 128 * c / 21]
    )


def read():
    ops = signal_grid()
    readings = {}
    for name, rho in launches():
        for g in (A, B):
            assert np.allclose(g @ rho @ g.conj().T, rho, atol=1e-13, rtol=0)
        q, flux, pressure, active, analysed = scores(rho)
        q2, flux2, p2, second, _ = scores(rho, 0)
        assert np.max(abs(q - q2)) < 1e-14
        assert max(abs(flux).max(), abs(flux2).max()) < 1e-12
        odd = active[1::2][:2]  # 12 and 34
        edge = np.array([second[0], odd[0], second[2], odd[1], second[4]])
        contrast = np.einsum("ijkl,lk->ij", ops, rho).real
        hit = 1 / 3 + 2 * contrast / 3
        if name == "dephased":
            q0 = q
            c0 = contrast
        dc = contrast - c0
        estimate = recover(dc[2:5, 0])
        # One held comparison to 288 from the opposite end.
        held = np.array([-33, 24, 9]) @ estimate / 512
        moments = RADII * (COUNTS @ (q - q0)) / 4
        readings[name] = dict(
            leader_repeat=pack((3 - edge) / 4),
            isolated_odd=pack(analysed),
            q=pack(q),
            pressure=pack((pressure + p2) / 2),
            tag_hit=pack(hit),
            reconstructed_odd_change=pack(estimate),
            held_contrast_change=pack([held, dc[5, 0]]),
            moments=pack(moments),
            local_entropy_slopes=pack(moments * log(2) / (2400 * RADII)),
        )
    return dict(
        chart=chart(),
        unit=UNIT,
        preparation_ring=list(RING),
        blank=pack(1 / 3),
        settings=2400,
        tickets=COUNTS.tolist(),
        trials=readings,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
