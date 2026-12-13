"""Reconstruct integer packets, exchange projections and moving frequencies independently."""

import json
from hashlib import sha256
from fractions import Fraction as F
from mpmath.ctx_iv import MPIntervalContext
from model.candidate_laws.reciprocal_seam_v4.openwave.slice202 import threshold as th

iv = MPIntervalContext()
iv.dps = 64
UNIT = 1 << 30


def nearest(x):
    x = x * UNIT
    n = int((x + (0.5 if x > 0 else -0.5)).mid)
    assert abs(x - n) < 0.5
    return n


def rounded(z):
    return nearest(z.real), nearest(z.imag)


def packet(high):
    # At sin k = 3/sqrt(15), the two rapidity roots are sqrt(6) +/- 4.
    t = (1 + iv.sqrt(6) + (-4 if high else 4)) / 2
    h = iv.mpc(-1.5, t)
    r = (h + 3 - 1j) / (h + 3)
    norm = iv.sqrt(1 + abs(r) ** 2) * abs(h + 3 - 1j) ** 2 / 2
    empty = [
        [(h - 1j * (1 - p) + j) / (h - 1j * (1 - p) + 3) for p in range(2)]
        for j in range(3)
    ]
    tag = [iv.mpc(1), r]
    v = {}
    # Grow each ordered word one site at a time. The tag count chooses the vacancy factor.
    start = iv.mpc(1) / norm
    for i in range(2):
        second = start * tag[i]
        for j in range(i + 1, i + 81):
            third = second * tag[j % 2]
            for k in range(j + 1, j + 81):
                v[i, j, k] = rounded(third * tag[k % 2])
                third *= empty[2][k % 2]
            second *= empty[1][j % 2]
        start *= empty[0][i]
    w = []
    slope = iv.mpc(-1, 2 * iv.sqrt(6)) / 5
    phase = iv.mpc(1)
    for j in range(300):
        w.append(rounded(phase * iv.sin(iv.pi * (j + 1) / 301)))
        phase *= slope
    return w, v


def project(modes):
    # Occupation bit strings. Two vacant guard sites allow triples touching site zero.
    out = [{} for _ in range(4)]

    def odd(bank, word, j, a, b):
        pair = (word >> j) & 3
        if pair in (0, 3):
            return
        if pair == 2:
            word ^= 3 << j
            a, b = -a, -b
        x, y = bank.get((j, word), (0, 0))
        bank[j, word] = x + a, y + b

    for sites, (a, b) in modes.items():
        if a == b == 0:
            continue
        word = sum(4 << x for x in sites)
        for left in {x + d for x in sites for d in (0, 1, 2)}:
            parity = left % 2
            active, other = left + parity, left + 1 - parity
            odd(out[2 * parity], word, active, a, b)
            # Twice the active visit is (1-i)I+(1+i)S.
            moved = word ^ (3 << active) if ((word >> active) & 3) in (1, 2) else word
            odd(out[2 * parity + 1], word, other, a + b, b - a)
            odd(out[2 * parity + 1], moved, other, a - b, b + a)
    return out


def response(bank, taper):
    # The one-cell bank and both two-cell banks 1+T and 1+iT, for T a two-site shift.
    one = sum(a * a + b * b for a, b in bank.values())
    rr = ii = one
    for (j, w), (a, b) in bank.items():
        x, y = bank.get((j + 2, w << 2), (0, 0))
        rr += (x + a) ** 2 + (y + b) ** 2 - x * x - y * y
        ii += (x - b) ** 2 + (y + a) ** 2 - x * x - y * y
    # Correlations vanish beyond consecutive cells. An exterior is unchanged
    # outside the same three sites, so two inputs can't move their first tag
    # more than two places. Cells two apart have first tags at least three apart.
    exact = one * sum(a * a + b * b for a, b in taper)
    for (a, b), (x, y) in zip(taper, taper[1:]):
        exact += (a * x + b * y) * (rr - 2 * one) + (a * y - b * x) * (ii - 2 * one)
    return exact


def test_integer_packets():
    saved = json.loads((th.HERE / "threshold.json").read_bytes())
    assert (saved["cells"], saved["cutoff"], saved["unit"]) == (300, 80, UNIT)
    for high, row in zip((False, True), saved["preparations"], strict=True):
        w, m = packet(high)
        assert (w, m) == th.prepare(high=high)
        digits = json.dumps(
            [w, [list(key + v) for key, v in m.items()]], separators=(",", ":")
        )
        assert sha256(digits.encode()).hexdigest() == row["preparation_sha256"]
        norm = sum(a * a + b * b for a, b in m.values())
        full = norm * sum(a * a + b * b for a, b in w)
        readings = [
            F(response(bank, w), factor * full)
            for bank, factor in zip(project(m), (2, 8, 2, 8), strict=True)
        ]
        assert readings == [F(p) for pair in row["sign_sums"] for p in pair]
        q = readings[0] + readings[2] + 2 * (readings[1] + readings[3])
        assert q == F(row["q"])
        # Translate the complete packet by one cell and compare overlap.
        x = y = 0
        for (a, b), (c, d) in zip(w, w[1:]):
            x += norm * (a * c + b * d)
            y += norm * (a * d - b * c)
        assert [F(x, full), F(y, full)] == list(map(F, row["z"]))
        assert th.banks(w, m) == (
            q,
            F(x, full),
            F(y, full),
            [readings[:2], readings[2:]],
        )
        assert (q > 2) if high else (q < F(1, 2))


def test_unwrapped_gaps():
    saved = json.loads((th.HERE / "threshold.json").read_bytes())
    fs = []
    for n, rec in zip((1, 2, 3), saved["low_branch_minima"], strict=True):
        assert rec["n"] == n
        # E'_low = 2s/sqrt(n^2+s^2) increases strictly with s=sin k.
        # On [-pi/2,pi/2] it crosses 1/2 once. The high line is never lower.
        assert 2 / iv.sqrt(n * n + 1) > 0.5
        c = iv.sqrt(15 - n * n)
        k = iv.atan2(n, c)
        s = iv.sin(k)
        assert 0 < k and k < iv.pi / 2 and 0.5 in 2 * s / iv.sqrt(n * n + s * s)
        assert 2 * n * n * iv.cos(k) / (n * n + s * s) ** iv.mpf("1.5") > 0
        lines = []
        for sign in (1, -1):
            # Independent inversion of ordered amplitudes Z and lambda.
            u = c + 4 * sign
            a = n * n + u * u - 1
            d = u * u - n * n - 1
            assert d * sign > 0 and a > 0
            x = iv.mpc(d, 2 * n * u)
            z = x / iv.mpc(d, -2 * n * u)
            lam = iv.mpc(a, -2 * n) / iv.mpc(a, 2 * n)
            e = 2 * iv.atan2(2 * n, a)
            assert 0 < e and e < iv.pi
            assert abs(z - iv.mpc(iv.cos(2 * k), iv.sin(2 * k))) < 1e-55
            assert abs(lam - iv.mpc(iv.cos(e), -iv.sin(e))) < 1e-55
            lines.append(e)
        assert lines[0] < lines[1]
        assert abs(th.frequency(n, rec["k"]) - lines[0]) < 1e-14
        f = lines[0] - k / 2
        fs.append(f)
        for key, z in zip(("k", "frequency", "moving"), (k, lines[0], f), strict=True):
            assert abs(rec[key] - z) < 1e-14
    a, b, c = fs
    # The three minimizing comparisons are inside a single four-sweep arc.
    # The whole spectrum need not fit that arc.
    for f in (a, b, c, a + b, 3 * a):
        assert -iv.pi < 4 * f and 4 * f < 0
    gaps = (a + b - c, 3 * a - c)
    for d, y, lo in zip(
        gaps,
        saved["split_moving_gaps"],
        ("0.00834601873891", "0.01066562355982"),
        strict=True,
    ):
        assert iv.mpf(lo) < d and d < iv.mpf(lo) + iv.mpf("1e-14")
        assert abs(d - y) < 1e-14


def exact(s):
    q = F(s)
    return iv.mpf(q.numerator) / q.denominator


def test_outward_bounds():
    saved = json.loads((th.HERE / "threshold.json").read_bytes())
    c0 = exact("63245553/100000000")
    assert abs(c0 - iv.sqrt(exact("2/5"))) < 1e-8
    g = 2 * (3 - iv.sqrt(5 + 4 * c0)) - 4 * (1 - c0) / 3
    lip = 4 / iv.sqrt(5 + 4 * c0) - exact("4/3")
    assert g > 0 and lip > 0
    for row in saved["preparations"]:
        q = exact(row["q"])
        x, y = map(exact, row["z"])
        for b in row["bounds"]:
            e = exact(b["tolerance"])
            c = iv.sqrt((1 + x + e) / 2)
            spread = iv.sqrt(
                (1 - (-(x + e) + 2 * iv.sqrt(6) * (y - e)) / 5) / 2
            ) + iv.mpf("1e-8")
            assert b["spread_upper"] >= spread
            gap = 2 * (3 - iv.sqrt(5 + 4 * c)) - q - e
            assert abs(b["signed_margin_ppm"] - gap * 1000000) < 1
            penalty = 3 * iv.sqrt(2) * iv.pi**2 / (b["cutoff"] - 2) ** 2
            bound = 1 - (q + e - 4 * (1 - c) / 3 + lip * spread + penalty) / g
            if row["branch"] == "low":
                assert b["close_ppm"] < 1000000 * bound and b["close_ppm"] >= 340782
            else:
                assert bound < 0 and b["close_ppm"] == 0
