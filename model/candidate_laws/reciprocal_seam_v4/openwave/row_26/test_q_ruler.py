"""Second-lag electric ratios, one-ring check and a stiffness ambiguity."""

from fractions import Fraction as F

from . import q_strip as s

Q, M, BK, RETURN = 12, 3, 1, 10
TIPS = (Q, BK, RETURN)
RIVAL = {Q: 26, M: 6, BK: 8, RETURN: 11}
DRIVES = (
    (1, 0, 0),
    (0, 1, 0),
    (0, 0, 1),
    (1, -1, 0),
    (1, 1, 0),
    (1, 1, -4),
    (1, 1, -3),
)


def actual(g, before, drive, reads=s.READS):
    """Phase impulse after field record one. No massive step here."""
    copies = []
    for sign in (-1, 1):
        e, mag = before
        z = mag.copy()
        for dart, n in zip(s.PULSES, drive, strict=True):
            for d, k in ((dart, -1), (dart[::-1], 1)):
                i = g.index[d]
                z[i] += F(sign * n * k, g.area[i])
        first = s.q.fb.step(g, (e, z))
        assert all(d in g.index for d, x in first[0].items() if x)
        second = s.q.fb.step(g, first)
        copies.append([[state[0][d] for d in reads] for state in (first, second)])
    lo, hi = copies
    return [
        [(a - b) / 2 for a, b in zip(u, v, strict=True)]
        for u, v in zip(hi, lo, strict=True)
    ]


def potential(g, drive, mass=None, springs=None):
    # First two responses of the dual scalar. Relative kinetic factors
    # 6K_i=A_i, so the stiffness of each boundary side is 1/9 here.
    first = [F()] * len(g.area)
    for tip, weight in zip(TIPS, drive, strict=True):
        first[tip] = F(weight)
    first[M] = -F(sum(drive), 2)
    nxt = [2 * a for a in first]
    for i, a in enumerate(first):
        if not a:
            continue
        for dart in g.boundary[i]:
            j = g.index[dart[::-1]]
            nxt[i] -= a / (9 * g.area[i])
            nxt[j] += a / (9 * g.area[j])
    for i, d in (mass or {}).items():
        nxt[i] -= first[i] * d
    for (i, j), w in (springs or {}).items():
        assert any(g.index[d[::-1]] == j for d in g.boundary[i])
        f = w * (first[i] - first[j])
        nxt[i] -= f / g.area[i]
        nxt[j] += f / g.area[j]
    return first, nxt


def strip(g, pair):
    return [[a[g.index[d]] - a[g.index[d[::-1]]] for d in s.READS] for a in pair]


def ratios(q, b):
    return (
        q[1][0] * b[0][1] / (b[1][0] * q[0][1]),
        b[1][2] * q[0][1] / (q[1][2] * b[0][1]),
    )


def test_massless_lags_on_actual_closures():
    p, h, panel, ids = s.q.apparatus()
    assert p.faces["runs"]["level202-r3000"] == s.MANIFEST
    g = p.chart
    assert [g.index[d] for d in s.READS[:4]] == [Q, M, BK, RETURN]
    for idx in ids:
        e = s.q.sharp(h, panel, idx, False)
        before = s.q.fb.step(g, (e, [F()] * len(g.area)))
        for drive in DRIVES:
            measured = actual(g, before, drive)
            assert measured == strip(g, potential(g, drive))
    a, b = [strip(g, potential(g, row)) for row in DRIVES[:2]]
    assert a[1][:3] == [F(10, 9), -F(2, 3), -F(1, 18)]
    assert b[1][:3] == [-F(1, 9), -F(11, 18), F(7, 6)]
    assert ratios(a, b) == (-10, -21)


def test_mass_forecast_and_stiffness_alias():
    g = s.q.apparatus()[0].chart
    mass = {Q: F(1, 16), BK: F(1, 64), M: F(1, 32), RETURN: F(1, 24)}
    springs = {(i, j): g.area[i] * mass[i] for i, j in RIVAL.items()}
    dart = s.link(7458, 7459)
    assert (g.index[dart], g.index[dart[::-1]]) == (Q, 26)
    for drive in DRIVES:
        massive = potential(g, drive, mass)
        fake = potential(g, drive, springs=springs)
        assert strip(g, massive) == strip(g, fake)
        if drive == DRIVES[0]:
            assert massive[1][Q] - massive[1][26] - (fake[1][Q] - fake[1][26]) == F(
                1, 80
            )
        for i, j in RIVAL.items():
            # The held rim i -> j reads the extra recoil of the neighbour.
            assert (
                massive[1][j]
                == fake[1][j] - massive[0][i] * mass[i] * g.area[i] / g.area[j]
            )
    # A detector gain is independent at each site and lag but common
    # across launches. A pulse amplitude is common across listeners.
    a, b = [strip(g, potential(g, row, mass)) for row in DRIVES[:2]]
    for records, pulse in ((a, 3), (b, 7)):
        for k, row in enumerate(records):
            for j, value in enumerate(row):
                row[j] = value * (2 + 5 * k + j) * pulse
    x, y = ratios(a, b)
    assert (x + 10) / 9 == mass[Q]
    assert (y + 21) / 18 == mass[BK]
    # A launch-specific change of receiver gain spoils this inference.
    a[1][0] *= 2
    assert ratios(a, b)[0] == 2 * x


def test_opposed_one_ring_and_precision():
    p, h, panel, ids = s.q.apparatus()
    g = p.chart
    ring = {Q, BK} | {g.index[d[::-1]] for i in (Q, BK) for d in g.boundary[i]}
    assert len(ring) == 12 and RETURN not in ring
    parents = {Q: M, BK: M, M: RETURN}
    for i in (Q, BK):
        for d in g.boundary[i]:
            parents.setdefault(g.index[d[::-1]], i)
    assert set(parents) == ring
    assert all(
        any(g.index[d[::-1]] == j for d in g.boundary[i]) for i, j in parents.items()
    )

    darts = {
        i: min(d for d in g.boundary[i] if g.index[d[::-1]] == j)
        for i, j in parents.items()
    }

    def total(edges):
        answer = 0
        for i in ring:
            j = i
            while j != RETURN:
                answer += g.area[i] * edges[j]
                j = parents[j]
        return answer

    for idx in ids:
        e = s.q.sharp(h, panel, idx, False)
        before = s.q.fb.step(g, (e, [F()] * len(g.area)))
        lag1, lag2 = actual(g, before, (1, -1, 0), darts.values())
        for row in (lag1, lag2):
            assert total(dict(zip(darts, row, strict=True))) == 0

    d = {Q: F(1, 16), BK: F(1, 64)}
    for springs in ({}, {(Q, 26): F(1, 16), (BK, 8): F(1, 64), (M, Q): F(1, 23)}):
        records = []
        for mass in ({}, d, {Q: d[BK], BK: d[Q]}):
            _, vals = potential(g, (1, -1, 0), mass, springs)
            assert vals[RETURN] == 0
            observed = total({i: vals[i] - vals[j] for i, j in parents.items()})
            assert observed == mass.get(BK, 0) - mass.get(Q, 0)
            records.append(observed)
        # Illustrative AD then AC with opposite squared-duration shifts.
        assert records[2] - records[1] == F(3, 32)
    # Weights of the three tree levels cover every error once per hop.
    weight = sum(g.area[i] * (1 if i == M else 2 if i in (Q, BK) else 3) for i in ring)
    assert weight == 48
