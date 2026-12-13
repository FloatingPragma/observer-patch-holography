"""Check sector selection, all recovered responses and the reversed order."""

import json
from pathlib import Path

import numpy as np
import sympy as sp

from . import neutral_escape as m, test_escape_price as base

SAVED = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
N, P = slice(3), slice(3, 6)


def test_replay():
    m.a.verify(m.read(), SAVED)
    for key in ("manifest", "holders", "layers", "priorities", "unit", "budget"):
        assert SAVED[key] == base.SAVED[key]
    assert SAVED["count"] == 20
    source = base.SAVED["trials"]["20"]["compact"]
    for key in ("free", "probed"):
        rows = SAVED["trials"]
        unread = rows["unread"]["compact"][key]
        assert max(abs(np.subtract(unread, source[key]))) <= 1
        for label in ("compact", "split"):
            total = sum(np.array(rows[k][label][key]) for k in ("0", "1/3", "1"))
            if key == "probed":
                # On a sector miss the detector emits a fair random bit.
                total -= base.UNIT
            assert max(abs(total - rows["unread"][label][key])) <= 2


def test_projectors_and_vacancy_order():
    # The two vacancies on a split have neutral ranks 2 and 3.
    groups = m.neutral.sectors(m.a.e.m.sector(12)[0])
    args = m.a.e.m.sector(12)
    x, _, _, split = m.a.e.setup(*args)
    active = np.any(x != 0, axis=(1, 2))
    assert np.flatnonzero(active[groups].any(0)).tolist() == [3]
    mask = split[groups]
    assert np.flatnonzero(mask.any(0)).tolist() == [2]
    vac = np.diag([0, 0, 1, 0, 0, 0])
    for key, p in m.projectors().items():
        np.testing.assert_allclose(p @ p, p, rtol=0, atol=1e-14)
        np.testing.assert_allclose(
            m.neutral.K @ p, float(eval_key(key)) * p, rtol=0, atol=1e-14
        )
        assert np.linalg.norm(p @ vac - vac @ p) > 0.4
        if key == "1":
            np.testing.assert_allclose(p @ vac @ p, p / 6, atol=1e-14, rtol=0)


def eval_key(key):
    return {"0": 0, "1/3": 1 / 3, "1": 1}[key]


def test_sector_order():
    # Each row gives N, P, cross, and per-signal minimum joint compact
    # frequencies in billionths. A zero entry skips the requested lower bound.
    for key, n, p, both, minimum in [
        ("1", 1029, 119, 1043, 19),
        ("1/3", 533, 1248, 769, 540),
        ("0", 0, 323, 0, 1000),
        ("unread", 90, 779, 438, 3400),
    ]:
        full = base.calibrated(key, SAVED)
        for sl, delta in ((N, n), (P, p)):
            for i in (0, 2):
                x, y = (q[sl, sl] for q in full[i : i + 2])
                base.positive(x - minimum * (base.SCALE // 10**9) * sp.eye(3))
                base.positive(y)
                base.positive(15 * x - y)
            if delta:
                base.tensor_bound(full, sl, sl, delta)
        if both:
            base.tensor_bound(full, N, P, both)


def test_independent_preparations_and_reversals():
    for key, sl, lo, hi in [
        ("1", N, 1147, 1125),
        ("1/3", N, 1163, 1139),
        ("1/3", P, 1269, 1171),
        ("0", P, 1267, 1260),
    ]:
        g, b, h, c = (x[sl, sl] for x in base.calibrated(key, SAVED))
        base.positive(100 * b - lo * g)
        base.positive(hi * h - 100 * c)
    g, b, h, c = (x[P, P] for x in base.calibrated("1", SAVED))
    assert (100 * b - 1195 * g).det() < 0 and (1210 * h - 100 * c).det() < 0
    g, b, h, c = base.calibrated("0", SAVED)

    def diff(j):
        return b[j, j] / g[j, j] - c[j, j] / h[j, j]

    assert -522 < 1000 * diff(0) < -521
    assert 1491 < 1000 * diff(2) < 1492


def test_compact_identity_after_recording_the_sector():
    """All six inputs, including cross-class superpositions. Only free copies."""

    # Each exact hit effect has units of 1/(4*10^12). An absolute error
    # 2e-12 on each of the 36 probabilities costs <32 in trillionths.
    def hit(key):
        return 2 * base.form(SAVED["trials"][key]["compact"]["free"])

    def above(q, bound):
        base.positive(q - (bound + 100) * 4 * sp.eye(q.rows))

    def below_minimum_candidate(q, bound):
        # Negative determinant implies a strictly negative direction.
        assert (q - (bound - 100) * 4 * sp.eye(6)).det(method="domain-ge") < 0

    h = 2 * base.form(base.SAVED["trials"]["20"]["compact"]["free"])
    above(h, 570000)
    below_minimum_candidate(h, 572000)
    for key, lo, hi in [("0", 44, 882), ("1/3", 19, 918), ("1", 0, 472)]:
        q = hit(key)
        assert 32 * (1000 + hi) < 70000
        if lo:
            base.positive(1000 * q - lo * h - 70000 * 4 * sp.eye(6))
        base.positive(hi * h - 1000 * q - 70000 * 4 * sp.eye(6))

    above(hit("0"), 100000)
    above(hit("1/3"), 39000)
    below_minimum_candidate(hit("0"), 102500)
    below_minimum_candidate(hit("1/3"), 40000)
    assert 4 * (102500 + 40000) == 570000

    # The compact colour comparison keeps one ray. Each accepted charge
    # layout has one uniform neutral order direction, giving at most four.
    (words, _, _, cuts), _, _ = m.a.e.m.sector(12)
    compact = ((cuts**2).sum(1) == 12) & (cuts[:, 5] == 0) & (words[:, 5:7] == 1).all(1)
    assert len(np.unique(cuts[compact], axis=0)) == 4
    u = m.projectors()["1"]
    np.testing.assert_allclose(u, np.ones_like(u) / 6, rtol=0, atol=1e-15)
    q = hit("1")
    above(q[:4, :4], 4000)
    for index in (N, P):
        above(q[index, index], 19000)
