"""Spatially disjoint instruments on one Hinge or Hinge Return release."""

from fractions import Fraction as Q

import numpy as np

from ..hinge import law
from ..hinge.packet_clock.field import Patch, align, unfold, weights
from ..hinge.screen import Screen
from .replay import digest, execute, independent

GROUPS = ((832, 1856, 2880), (3840, 8000, 10048))
SEEDS = (14130236, 14130237)


def setup(s, first, loaded):
    base = -np.sign(first).astype(np.int8)
    change = np.ones(s.n_homes, dtype=np.int8)
    extra = np.zeros(s.n_homes, dtype=bool)
    visited = set()
    for i, group in enumerate(GROUPS):
        for role, home in enumerate(group):
            chart = unfold(s, home, 30)
            assert not visited.intersection(chart)
            visited.update(chart)
            frame, bad = align(s, chart, base)
            assert not bad
            for h, (x, y, side, _, _) in chart.items():
                flip = (role == 0 and h == home) or (
                    role == 2 and side == 0 and x % 12 == y % 12 == 0
                )
                change[h] = frame[h] * (-1 if flip else 1)
                extra[h] = i == loaded
    op = base * change[:, None] * change[s.across]
    parent, _ = law.tree(s)
    cells = np.flatnonzero(parent >= 0)
    h, k = s.slot(cells, parent[cells])
    use = extra[h] | extra[s.across[h, k]]
    a, b = h[use], k[use]
    op[a, b] *= -1
    op[s.across[a, b], s.back[a, b]] *= -1
    return op


def acquire(s, opening, control, horizon):
    words = execute(s, opening, control=control, length=horizon)
    if control:
        signs, _, counts = law.settle(s, opening)
        x = law.start(s, counts.astype(object))
        for t, row in enumerate(words, 1):
            x = law.step(s, signs, x)
            assert np.array_equal(x, row * 3**t)
    else:
        independent(s, opening, 0, None, words)
    return words, digest(words)


def run(seed, control):
    s = Screen(5)
    pilot, start = acquire(s, law.opening(s, seed), control, 1)
    loaded = 1 - SEEDS.index(seed)
    op = setup(s, pilot[0], loaded)
    words, sha = acquire(s, op, control, 15)
    return s, words, dict(seed=seed, pilot=start, sha256=sha, loaded=loaded)


def orient(s, chart, first):
    """Fix the frame sign at a common unflipped neighbour in the second half."""
    frame, bad = align(s, chart, -np.sign(first).astype(np.int8))
    if bad:
        raise ValueError("Detector lies outside a regular patch")
    anchor = next(h for h, row in chart.items() if row[:3] == (0, 0, 1))
    return {h: frame[h] * frame[anchor] for h in chart}


def oscillator(s, home, words):
    """A projector on one periodic cell. No subtraction or launch magnitude."""
    chart = unfold(s, home, 18)
    field = Patch(s, home, 12, words[0])
    frame = orient(s, chart, words[0])
    index = {h: i for i, h in enumerate(field.ids)}
    period = {}
    for h, (x, y, side, _, r) in chart.items():
        if side or x % 2 or y % 2 or r > 16:
            continue
        i, j = x // 2, y // 2
        w = frame[h] * (-1) ** ((i + j) % 2) * weights(i, j)[0]
        period.setdefault((i % 6, j % 6), (index[h], w))
    if len(period) != 36:
        raise ValueError("Incomplete clock")
    out = []
    for row in words[:12]:
        m = row[field.ids].sum(axis=1)
        v = 3 * m + field.shift(m)
        out.append(sum(v[i] * w for i, w in period.values()))
    return out


def pulse(s, home, ref, words, control):
    """Compare measured lane sums in two disks and extend the finite contrast by zero."""
    field = Patch(s, ref, 15, words[0])
    index = {h: i for i, h in enumerate(field.ids)}
    source = unfold(s, home, 15)
    lookup = {v[:3]: h for h, v in source.items()}
    gauge = orient(s, source, words[0])
    quiet = unfold(s, ref, 15)
    basis = orient(s, quiet, words[0])
    assert set(basis.values()) == {1} and not field.conflicts
    # The receipt from the source centre measures its launch scale.
    m = abs(words[0, s.across[home, 0], s.back[home, 0]])
    launch = m if control else 6 - m
    main = [lookup[v[:3]] for v in quiet.values()]
    bg = list(quiet)
    sign = np.array([gauge[h] for h in main])
    ids = [index[h] for h in bg]
    data = []
    for row in words:
        y = np.zeros(len(field.ids), dtype=object)
        y[ids] = (row[bg].sum(axis=1) - row[main].sum(axis=1) * sign) * Q(1, 6 * launch)
        b = field.shift(y)
        f = field.forms @ y[field.pick]
        g = field.forms @ b[field.pick]
        channels = [
            (3 * f[0] + g[0]) / 6,
            (3 * f[0] - g[0]) / 6,
            (2 * f[1] + g[1]) / 4,
            (2 * f[1] - g[1]) / 4,
            f[2] / 2,
        ]
        density = 54 * y + 27 * b - field.shift(field.shift(b))
        norm, xx, xy, yy = field.moment_forms @ density
        assert norm == 108 * channels[0]
        # The complementary projector reads the opposite extremum on this same disk.
        total, u, v, w = field.moment_forms @ (108 * y - density)
        assert total == 108 * channels[1]
        data.append(
            (*channels, xx / 108, xy / 108, yy / 108, u / 108, v / 108, w / 108)
        )
    return launch, list(zip(*data))
