"""Check locality from the charge values and the two independent visit rotations."""

from itertools import combinations, permutations
import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np
from scipy.linalg import expm, schur

from ...runner import check
from . import three_way as m

DOC = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
PANELS = json.loads((m.l.ROOT / "slice202/long_13952.json").read_bytes())["panels"]
LINES = json.loads((m.l.ROOT / "rest_reference/beat.json").read_bytes())["panels"]


def test_readings():
    check(m.read(), DOC)
    assert DOC["absolute_rest_energy"] is None and DOC["issuers"] == 164592
    for p in DOC["panels"].values():
        a, b = sorted([p["plus"], p["minus"]], key=lambda q: q["source_excess"])
        assert b["sweep_excess"][0] - a["sweep_excess"][1] > 0.544
        assert abs(b["yes_A_10"] - a["yes_A_10"]) / m.N > 0.027
        assert b["conserved_duration"] - a["conserved_duration"] > 0.448


def test_all_logarithms():
    # In cyclic and reflected arrangements labelled by the lower position H,A,B,
    # one physical contact exchanges the two triples, applying its transposition
    # to the lower address. This gives opposite swap signs in the two blocks.
    iv = MPIntervalContext()
    iv.dps = 40
    g = iv.pi / 4
    for key, p in PANELS.items():
        h, f = LINES[key]["h"], LINES[key]["f"]
        v = [
            iv.mpf(x) / 108
            for x in ((h + 3) ** 2 + f * f, h * h + f * f, h * h + (f + 3) ** 2)
        ]

        def visit(i, s):
            j = i + 1
            d = (v[i] - v[j]) / 2
            r = iv.sqrt(g * g + d * d)
            z = iv.exp(-iv.j * ((v[i] + v[j]) / 2 + g))
            y = iv.j * iv.sin(r) / r
            a = iv.zeros(3)
            a[i, i] = z * (iv.cos(r) - d * y)
            a[j, j] = z * (iv.cos(r) + d * y)
            a[i, j] = a[j, i] = z * s * g * y
            a[2 - 2 * i, 2 - 2 * i] = iv.exp(-iv.j * (v[2 - 2 * i] + (1 - s) * g))
            return a

        rows = []
        for s in (1, -1):
            a, b = visit(0, s), visit(1, s)
            z = b * a if p["birth_first"] else a * b
            upper = [z[i, j] for i, j in combinations(range(3), 2)]
            lower = [z[j, i] for i, j in combinations(range(3), 2)]
            pairs = list(zip(upper, lower, strict=True))
            rows.append(
                [(x.real + y.real) / 2 for x, y in pairs]
                + [(x.imag - y.imag) / 2 for x, y in pairs]
            )
            rows.append(
                [(x.imag + y.imag) / 2 for x, y in pairs]
                + [(y.real - x.real) / 2 for x, y in pairs]
            )
        r = iv.matrix(rows)
        gram = r * r.T
        # Leibniz expansion avoids selecting interval pivots.
        det = 0
        for order in permutations(range(4)):
            term = 1
            for i, j in enumerate(order):
                term *= gram[i, j] * (-1) ** sum(k > j for k in order[:i])
            det += term
        assert det > iv.mpf("3.5e-10")
        assert abs(det - DOC["panels"][key]["gram_determinant"]) < iv.mpf("1e-15")
        # Width and distinctness with the independent beat_test.py enclosures.
        t = sorted(LINES[key]["even_phase"] + LINES[key]["odd_phase"])
        assert min(np.diff(t)) > 0.02 and 2 * max(v) + 4 * g < 4
        assert t[0] > 2 * min(v) + 0.01 and t[-1] < 2 * max(v) + 4 * g - 0.01


def test_direct_log_and_whole_turn():
    for key, p in PANELS.items():
        sector, _ = m.l.launch_floor.setup(p)
        a, b = [expm(-1j * sector._generator(q)) for q in sector.layers]
        u = b @ a
        d, x = schur(u, output="complex")
        t = (-np.angle(d.diagonal())) % (2 * np.pi)
        k = (x * t) @ x.conj().T
        r = DOC["panels"][key]
        assert abs((k[0, 0].real - t.min()) - r["sharp"]["source_excess"]) < 1e-12
        i, j, _ = r["order"]
        assert (
            abs(
                2 * k[i, j].imag
                + r["plus"]["source_excess"]
                - r["minus"]["source_excess"]
            )
            < 1e-12
        )
        # Reversing the real contacts conjugates K. A common energy addition
        # leaves the excess fixed. One extra turn leaves only whole-sweep U fixed.
        np.testing.assert_allclose(expm(-1j * k.conj()), a @ b, atol=1e-13)
        n = int(t.argmax())
        t[n] += 2 * np.pi
        rival = (x * t) @ x.conj().T
        np.testing.assert_allclose(expm(-1j * rival), u, atol=1e-13)
        assert t.max() > r["envelope"][1]
        assert abs(rival[0, 0] - k[0, 0]) > 0.5
