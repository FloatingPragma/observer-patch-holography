"""Independent field replay and exact linear witnesses for the Q weight test."""

import json
from fractions import Fraction as F

from . import q_weights as w


def test_ledger_and_common_calibration():
    data = json.loads(w.OUT.read_text())
    assert data == json.loads(json.dumps(w.report()))
    p, h, s, order = w.q.run.setup()
    g = p.chart
    gate = tuple(p.reg["panels"]["Q"]["tap"])
    settings = data["settings"]
    for name, rec in settings.items():
        launches = w.fields(g, h, s, order, name)
        raw = []
        rows = [[] for _ in g.area]
        for e in launches:
            ee, b = w.q.run.bs.pw.iw.wave.advance(g, e, [F()] * len(g.area))
            assert sum(v * v for v in e.values()) == 2 * rec["total_in_chi"]
            raw.append(18 * ee[gate])
            # Complete the square independently of the mixed-term formula.
            for i, bd in enumerate(g.boundary):
                z = b[i] / (3 * g.area[i])
                u = (
                    sum((ee[d] - z) ** 2 for d in bd) / 2
                    + (9 * g.area[i] - F(len(bd), 2)) * z * z
                )
                rows[i].append(81 * u)
        assert raw == rec["Q1_times_18"]
        assert [v - raw[0] for v in raw] == [0, 4, -4, 0]
        for side, t in zip(w.SIDES, rec["contrasts"], strict=True):
            a, b, c, d = rows[g.index[w.q.run.LINK(*side)]]
            assert [a - d, b - c, (b + c - a - d) / 2] == t
        assert rec["weighted"][2] == "1"
    for name in ("DE", "DL", "loop"):
        assert settings[name]["weighted"] == ["0", "0", "1"]
    assert settings["DE"]["Q1_times_18"] == settings["held"]["Q1_times_18"]
    assert settings["held"]["weighted"][:2] == ["-29", "181/2"]


def test_forced_span_and_held_zero_tangent():
    settings = json.loads(w.OUT.read_text())["settings"]
    assert settings["DL"]["contrasts"] == settings["loop"]["contrasts"]
    for i, (de, dl, held) in enumerate(
        zip(*(settings[k]["contrasts"] for k in ("DE", "DL", "held")), strict=True)
    ):
        a, b, t = de
        x, y, u = dl
        assert t == u == held[2]
        assert 65 * t - 7 * a + 7 * b + 5 * (x - a) + 65 * (y - b) == {
            0: -144,
            4: 72,
            5: 72,
        }.get(i, 0)
        assert held[0] == 7 * a + 25 * b - 3 * x - 29 * y - 29 * t
    assert max(w.WEIGHTS) - min(w.WEIGHTS) == 65


def test_equal_energy_certificate():
    settings = json.loads(w.OUT.read_text())["settings"]
    panels = [settings[k] for k in ("I", "II", "III", "IV", "V")]
    assert {x["total_in_chi"] for x in panels} == {24}
    for rows in zip(*(x["contrasts"] for x in panels), strict=True):
        a, b, t = zip(*rows, strict=True)
        assert len(set(t)) == 1
        assert (
            3 * t[0]
            + 2 * a[0]
            - b[0]
            - 4 * a[1]
            - b[1]
            - 2 * a[2]
            + b[2]
            - 3 * a[3]
            + 6 * a[4]
            == 0
        )
