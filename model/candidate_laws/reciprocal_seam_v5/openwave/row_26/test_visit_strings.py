"""Exact effects of conditioned U records and replay of the held T comparisons."""

import json
from itertools import combinations

import numpy as np

from . import visit_strings as m
from .test_ray_transport import BASIS, INDEX, STEPS, initial, lookup, rank_mod, swap

P = 1009
MOVES = [swap(k) for layer in STEPS for k in layer]
HIT = np.array([6 in pair for pair in BASIS])[:, None]


def advance(x, y, modular=False):
    """Integer real and imaginary numerators. Nine omitted factors of 1/2."""
    for s in MOVES:
        dx, dy = x - x[..., s, :], y - y[..., s, :]
        x, y = 2 * x - dx + dy, 2 * y - dx - dy
        if modular:
            x, y = x % P, y % P
    return x, y


def effects(age=0, bits=7, broad=False):
    if broad:
        x = np.zeros((45, 16), dtype=np.int64)
        for j in range(16):
            x[lookup(j // 2, 8 + j % 2), j] = 1
        y = np.zeros_like(x)
    else:
        x, y = (initial()[:, :, INDEX] % P).astype(np.int64)
    for _ in range(age + 1):
        x, y = advance(x, y, True)
    x, y = x[None], y[None]
    for _ in range(bits):
        x, y = advance(x, y, True)
        x, y = (
            np.stack([z * ~HIT, z * HIT], axis=1).reshape(-1, 45, z.shape[-1])
            for z in (x, y)
        )
    xt, yt = x.transpose(0, 2, 1), y.transpose(0, 2, 1)
    a, b = xt @ x + yt @ y, xt @ y - yt @ x
    i, j = np.triu_indices(x.shape[-1], 1)
    return np.c_[a.diagonal(axis1=1, axis2=2), a[:, i, j], b[:, i, j]] % P


def test_seven_or_nine_and_adjacent_ambiguity():
    assert rank_mod(effects(broad=True, bits=9), P) == 256
    # A first hit places the other neutral on one of only nine seats.
    assert HIT.sum() == 9 and HIT.sum() ** 2 + 128 < 256
    tables = [effects(age=j, bits=8) for j in range(8)]
    # Ignoring the last bit gives the seven-bit effect, up to a common factor.
    seven = [(a[::2] + a[1::2]) % P for a in tables]
    for a in seven:
        assert rank_mod(a, P) == 100
    active = np.array([k // 2 % 3 != 2 for k in INDEX])
    i, j = np.triu_indices(10, 1)
    keep = np.r_[np.ones(10, bool), active[i] == active[j], active[i] == active[j]]
    assert keep.sum() == 52 and np.array_equal(keep, m.same_block())
    for i, j in combinations(range(8), 2):
        assert rank_mod(np.c_[tables[i], tables[j]], P) == 200 - int(j == i + 1)
        assert rank_mod(np.c_[seven[i][:, keep], seven[j][:, keep]], P) == 104
    young, old = m.home.ambiguity()
    # The exact one-list identity is checked independently in test_one_home.
    p = m.paths(m.home.launch() @ young[:, None], 0, 8)
    q = m.paths(m.home.launch() @ old[:, None], 1, 8)
    np.testing.assert_allclose(abs(p), abs(q), atol=1e-13, rtol=0)


def test_source_blocks_and_unread_control():
    z = initial()
    assert np.array_equal(z[:, :, :2] + z[:, :, 2:4], z[:, :, 6:8] + z[:, :, 8:10])
    rows = [lookup(i, 8) for i in range(8)]
    signs = np.array([-1, -1, 1] * 2)
    assert np.array_equal(z[:, rows[::2], ::2], z[:, rows[1::2], ::2] * signs)
    # HY = (H + i*c*activity_sign*Y)/sqrt(2) on each delivery.
    for c in (1, -1):
        a, b = z
        x = a[:, ::2] + c * signs * b[:, 1::2]
        y = b[:, ::2] - c * signs * a[:, 1::2]
        x, y = advance(x, y)

        def hit2(first, x=x, y=y):
            u, v = advance(x * first, y * first)
            return sum((u * u + v * v)[HIT[:, 0]]) @ [1, 1, 2, 1, 1, 2]

        den = 8 * 4 ** (59 + 18)
        assert hit2(1) * 64 == 13 * den
        assert (hit2(HIT) + hit2(~HIT)) * 512 == 81 * den


def test_tapes_offsets_and_held_counts():
    data = json.loads(m.OUT.read_bytes())
    reg = m.home.P.prepare()
    assert all(data[k] == reg[k] for k in ("manifest", "extract"))
    assert data["homes"] == list(m.home.P.HOMES)
    assert (data["trials"], data["seed"]) == (m.N, m.SEED)
    assert data["visits"] == list(range(2, 9))
    assert sorted(d["missed"] for d in data["banks"]) == list(range(8))
    assert max(w[-1] for w in m.calibration()[0]) < 0.214
    assert (
        abs(data["max_offset_allowance"] - max(w[-1] for w in m.calibration()[0]))
        < 1e-8
    )
    names = dict(m.home.joint.ensembles())
    assert {d["prepared"] for d in data["banks"]} == set(names)
    for d in data["banks"]:
        counts = np.array(d["u_strings"])
        assert counts.shape == (128,) and (counts >= 0).all() and counts.sum() == m.N
        age, pred, widths = m.decode(counts)
        assert age == d["missed"] == d["inferred"]
        law = names[d["prepared"]].ravel()
        v = m.paths(m.home.ray.starts(), age)
        p = (abs(v) ** 2).sum(axis=1) @ law
        assert np.max(abs(counts / m.N - p)) < 1e-5
        t = np.array(d["t_hits"]) / m.N
        target = m.home.sources()[[1, age + 8], 1].reshape(2, 36) @ law
        assert np.max(abs(t - target)) < 1e-5
        assert np.allclose(pred, d["predicted"], atol=1e-9, rtol=0)
        assert np.allclose(widths, d["allowance"], atol=1e-9, rtol=0)
        assert np.all(abs(t - pred) < widths)
        assert max(abs(t - pred)) < 0.000091 and max(widths) < 0.00170
