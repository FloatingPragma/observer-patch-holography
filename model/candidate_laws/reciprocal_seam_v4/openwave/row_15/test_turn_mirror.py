"""Signed reversal, sector floors and the two triples of calibrated probes."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import test_packet_width as port
from . import turn_mirror as m
from .test_residual import fixed

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_sweep():
    m.verify(m.read(), DATA)
    assert (
        DATA["clock_sha256"]
        == sha256((port.HERE / "clock_alias.json").read_bytes()).hexdigest()
    )
    assert DATA["unit"] == port.UNIT
    assert DATA["aligned"] == DATA["repeated"]
    assert DATA["bare"][3] - DATA["bare_repeated"][3] > 24_000_000
    effect = port.effect(DATA["aligned"])
    for cols, matrix, target in (
        ([0, 2, 3], effect, 800_000),
        ([1, 4, 5], port.D * port.ID - effect, 840_000),
    ):
        ix = np.array(cols + [i + 6 for i in cols])
        test = matrix - (target + 16) * (port.D // 10**6) * port.ID
        assert port.positive(test[np.ix_(ix, ix)])
    assert F(3474, 800) < F(4343, 1000) < F(5227, 1000)
    assert F(3474, 840) < F(4136, 1000) < F(5227, 1000)


def test_reversed_paths_and_signs():
    (w, _, _, cuts), _ = m.p.layout()
    pal = (w == w[:, ::-1]).all(axis=1)
    assert len(w) == 13860 and pal.sum() == 60 and (cuts[pal] ** 2).sum() == 1680
    assert (cuts**2).sum(axis=1).max() == 244
    assert m.support(w).sum() == 496
    # Independent determination of intermediate charges from the cuts.
    # Even links have final values, odd links have initial values.
    middle = cuts.copy()
    middle[:, :-1:2] = -cuts[:, -2::-2]
    y = np.diff(middle, axis=1, prepend=0)
    q = np.diff(cuts, axis=1, prepend=0)
    ok = np.ones(len(w), dtype=bool)
    for i in range(11):
        s = q[:, ::-1] if i % 2 else q
        ok &= (s[:, i] == y[:, i]) | (s[:, i] == y[:, i + 1])
        r = w.copy()
        r[:, [i, i + 1]] = w[:, [i + 1, i]]
        assert not ((r == w[:, ::-1]).all(axis=1) & ~pal).any()
    np.testing.assert_array_equal(ok, m.support(w))

    # Trace of reversal and of reversal times each ordered colour swap.
    rev = list(reversed(range(6)))
    assert fixed(rev, 2) - fixed(rev, 3) == 3
    signs = []
    for i in range(5):
        perm = rev.copy()
        perm[i], perm[i + 1] = perm[i + 1], perm[i]
        signs.append(fixed(perm, 3) - fixed(perm, 2))
    assert signs == [-1, -1, 1, -1, -1]
    total = 0
    for word in w[pal]:
        rank = 0
        for left, right in zip(word[:-1], word[1:], strict=True):
            if left == right:
                total += signs[rank] if left == 1 else 3
            rank += int(left == 1)
    assert total == 120


def test_sector_bound():
    ref = json.loads((port.HERE / "residual.json").read_bytes())
    uniform = next(x for x in ref["sectors"] if x["k"] == 1)
    assert abs(complex(uniform["normalized_u_re"], uniform["normalized_u_im"])) < 0.0171
    n = uniform["dimension"]
    assert n == 69300 and ref["manifest_sha256"] == DATA["manifest"]
    lo, hi = F(3141592, 10**6), F(3141593, 10**6)
    assert F(1863, 1000) ** 2 > 1 + (hi / 2) ** 2
    for sign in (1, -1):
        twice = n + sign * 180
        mu = (
            F(n * 52 + sign * 3 * 1680, 27) + (F(n * 31, 12) + sign * 465) * lo
        ) / twice
        tau = (n * F(18, 1000) + 496 * 5) / twice
        assert mu - F(3, 2) * hi - F(1863, 1000) * tau > F(5227, 1000)
        # Negative trace forces many prices above 4.343 + a turn.
        assert F(244, 27) + 11 * hi / 2 < F(2632, 100)
        threshold = F(4343, 1000)
        assert threshold + 2 * lo - F(2632, 100) - hi - 1 > -20
        gap = F(5227, 1000) - threshold
        assert gap == F(884, 1000)
        high = (twice // 2) * gap // 20 + 1
        assert (high, 3 * high) == ((1536, 4608) if sign == 1 else (1528, 4584))
