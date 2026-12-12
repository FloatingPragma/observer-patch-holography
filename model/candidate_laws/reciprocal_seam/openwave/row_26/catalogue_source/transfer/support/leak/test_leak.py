"""Exact replay plus an independent detector test with returns enabled."""

import json
import numpy as np
from . import read as r


def test_receipt():
    assert r.run() == json.loads(r.OUT.read_bytes())


def test_returning_shell():
    # Let all 100 faces evolve, with no assumption that the shell stays quiet.
    # Over a finite field even the selected 122 readings have full rank.
    base = json.loads(r.halo.PARENT.read_bytes())
    ring = json.loads(r.halo.HALO.read_bytes())
    g = {k: base[k] + ring[k] for k in ("faces", "missing")}
    links, _, c, a, _ = r.parent.esc.topology(g)
    receipt = json.loads(r.OUT.read_bytes())
    p = 1_000_003
    third = pow(3, -1, p)
    areas = list(map(int, a.diagonal()))
    mask = np.array([pow(t, -1, p) for t in areas], dtype=np.int64)
    c = np.array(c, dtype=np.int64)
    taps = [links.index(tuple(z)) for z in receipt["taps"]]
    flux = np.zeros((100, 122), dtype=np.int64)
    flux[:61, 61:] = np.diag(areas[:61])
    field = np.zeros((c.shape[0], 122), dtype=np.int64)
    field[:, :61] = c[:, :61]
    rows = []
    for i in range(8):
        flux = (flux - third * (c.T @ field)) % p
        field = (field + third * (c @ ((mask[:, None] * flux) % p))) % p
        rows.append(field[taps])

    def residue(x):
        f = r.s.Rational(x)
        return int(f.p) * pow(int(f.q), -1, p) % p

    assert not np.any(np.array(rows[:3])[:, :, 0])
    assert list(rows[3][:, 0]) == list(map(residue, receipt["fourth_pure_turn"]))
    observed = np.array([rows[i - 1][j] for i, j in receipt["appointments"]])

    def invertible(m):
        for i in range(122):
            pivot = i + np.flatnonzero(m[i:, i])[0]
            m[[pivot, i]] = m[[i, pivot]]
            m[i] = m[i] * pow(int(m[i, i]), -1, p) % p
            m[i + 1 :] = (m[i + 1 :] - m[i + 1 :, i, None] * m[i]) % p

    invertible(observed.copy())
    observed[receipt["omit_at_fixed_flux"]] = [0] * 61 + areas[:61]
    invertible(observed)
