"""Can the last holder anticipate the ordering of two released nines?"""

from functools import lru_cache
import json
from pathlib import Path

import numpy as np

from ..row_14 import mobile_charge as m
from . import nine_meter as n

FIELDS = ("duration", "squares", "odd", "centre", "two", "four", "three_tags")
WINDOWS = ((6, 300), (301, 600))
PATH = Path(__file__).with_suffix(".json")
UNIT = 10**8


def apparatus(c):
    """Lift the held line, changing only which neutral position is the vacancy."""
    k = 2 if c == 4 else 3
    q = 3 * (k - 2)
    old, stride, *_ = n.s.Guide().data if c == 4 else m.layouts()
    w = np.repeat(old, k, axis=0)
    w[np.arange(len(w)), np.where(old == 4)[1]] = 0
    w = w[np.argsort(w @ stride)]
    codes = w @ stride
    cuts = np.cumsum(np.asarray(m.mobile.m.Q)[w], axis=1) - q
    assert len(w) == 2520 and min(np.diff(codes)) > 0 and not cuts[:, -1].any()
    g = m.Positive((w, stride, codes, cuts))
    before = n.guide(False, -q)
    held = before.data[0][:, 9] == c
    v, _, _ = n.bank(c, False, -q)
    new = w[:, 9] == 0
    assert np.array_equal(before.data[0][held, :9], w[new, :9])
    base = w[new].copy()
    base[:, 9] = 4
    rank = np.where(base == 4)[1].reshape(-1, k)
    y = np.zeros((len(w), 5, k), complex)
    for a in range(k):
        words = base.copy()
        words[np.arange(len(words)), rank[:, a]] = 0
        ix = codes.searchsorted(words @ stride)
        assert np.array_equal(w[ix], words)
        y[ix, :, a] = v.reshape(-1, 5)[held]
    x = y.reshape(-1, k)
    assert np.linalg.norm(x.conj().T @ x - np.eye(k)) < 1e-11
    assert np.array_equal(before.data[-1][held, :9], cuts[new, :9])
    return g, x, q


def readers(g, q):
    w, _, _, cuts = g.data
    centre = np.where(w != 0)[1].reshape(-1, 9)[:, 4]
    dist = abs(np.arange(10) - centre[:, None])
    charges = np.diff(cuts, axis=1, prepend=-q) / 3
    assert np.array_equal(3 * charges, np.array(m.mobile.m.Q)[w])
    shells = [(charges * (dist == j)).sum(1) for j in (0, 2, 4)]
    squares = (cuts[:, :9] ** 2).sum(1) + q * q
    layout = ((w[w != 0].reshape(-1, 3, 3) == 1).sum(2) == 2).all(1)
    even = np.eye(5)
    for i in (0, 2, 4):
        even = even @ (np.eye(5) + g.signs[i]) / 2
    return np.array([squares, *shells]), layout, even


def effects(x, values, layout, even):
    k = x.shape[1]
    h = x.reshape(-1, 5, k)
    z = np.einsum("lca,lcb->lab", h.conj(), h)
    diag = (values @ z.reshape(len(h), -1)).reshape(-1, k, k)
    hits = (even @ h[layout]).reshape(-1, k)
    return (*diag, hits.conj().T @ hits)


@lru_cache(maxsize=2)
def release(c):
    g, x, q = apparatus(c)
    values, layout, even = readers(g, q)
    odd_questions = [
        sum((g.eye - g.gates[e][0]) * 0.5 for e in edges) for edges in n.s.LAYERS
    ]
    turns = [g.layer(b) for b in n.s.LAYERS]
    end = np.repeat(g.data[-1][:, 8], 5)
    k = x.shape[1]
    readings = []
    early = []
    for i in range(1, 21):
        x = turns[(i - 1) % 4] @ x
        if i in (16, 20):
            early.extend(x[end == e].conj().T @ x[end == e] for e in (-1, 3))
    early = np.array(early)
    cut = 3 * early[-1] - early[-2]
    step = 20
    for first, last in WINDOWS:
        assert step == 4 * (first - 1)
        step = 4 * last
        total = np.zeros((len(FIELDS), k, k), complex)
        for i in range(4 * (first - 1), 4 * last):
            j = i % 4
            squares, centre, two, four, tag = effects(x, values, layout, even)
            odd = x.conj().T @ (odd_questions[j] @ x)
            price = squares / 108 + (np.pi / 2) * odd
            if i in (4 * (first - 1), 4 * last - 1):
                derivative = x.conj().T @ (g.generator(n.s.LAYERS[j]) @ x)
                assert (
                    np.linalg.norm(price - derivative - np.eye(k) * q * q / 108) < 1e-10
                )
            total += np.array([price, squares, odd, centre, two, four, tag])
            x = turns[j] @ x
        total /= last - first + 1
        total[3:] /= 4
        readings.append(total)
    assert np.linalg.norm(x.conj().T @ x - np.eye(k)) < 1e-10
    return early, cut, np.array(readings)


def read(v, x):
    return np.einsum("i,...ij,j->...", v.conj(), x, v).real


def witness(positive, reference):
    """Interval for N-P + beta F for every coherence at equal endpoint weights."""
    _, f, all_p = positive
    dn = reference[2][:, 0, -1, -1].real
    beta = np.array([10, 24])
    r = beta[:, None, None] * f - all_p[:, 0]
    mid = dn + (r[:, 0, 0] + r[:, 2, 2]).real / 2
    half = abs(r[:, 0, 2])
    return beta, np.array([mid - half, mid + half]).T


def decode(channels, targets):
    """Resolve response operators, with no training launches or assumed phases."""
    k = targets.shape[-1]
    bank = np.array([np.eye(k), *channels])

    def flat(m):
        return np.hstack([a.reshape(len(a), -1) for a in (m.real, m.imag)])

    coef, _, _, singular = np.linalg.lstsq(flat(bank).T, flat(targets).T, rcond=1e-11)
    residual = targets - np.einsum("ab,aij->bij", coef, bank)
    return coef.T, residual, singular


def record(a):
    return np.rint(UNIT * np.asarray(a)).astype(np.int64).tolist()


def result():
    ref = release(4)
    pos = release(5)
    beta, bounds = witness(pos, ref)
    wire = n.s.wiring()
    predicted = {}
    for name, data in (("N", ref), ("P", pos)):
        rates, f, measurements = data
        channels = rates if name == "P" else f[None]
        coeffs, _, _ = decode(channels, measurements[:, 0])
        predicted[name] = record(coeffs)

    def case(recordings, v):
        early, f, means = recordings
        return dict(
            rates=record(read(v, early)),
            write20_F=record(read(v, f)),
            means=record(read(v, means)),
        )

    out = dict(
        N=case(ref, np.array([0, 1])),
        P=case(pos, np.array([0, 0, 1])),
        P_even=case(pos, np.array([1, 0, 1]) / np.sqrt(2)),
        P_odd=case(pos, np.array([1, 0, -1]) / np.sqrt(2)),
        P_i=case(pos, np.array([1, 0, 1j * np.sqrt(3)]) / 2),
        P_minus_i=case(pos, np.array([1, 0, -1j * np.sqrt(3)]) / 2),
    )
    return dict(
        unit=UNIT,
        wiring=wire,
        held_left=1557806145,
        windows=[list(w) for w in WINDOWS],
        columns=list(FIELDS),
        readings=out,
        all_launch_extrema={
            k: record(np.linalg.eigvalsh(x[2])[..., [0, -1]])
            for k, x in zip(("N", "P"), (ref, pos), strict=True)
        },
        affine_duration=predicted,
        rate_order=["C16", "L16", "C20", "L20"],
        beta=beta.tolist(),
        gap_plus_beta_F=record(bounds),
    )


if __name__ == "__main__":
    PATH.write_text(json.dumps(result(), indent=2) + "\n")
