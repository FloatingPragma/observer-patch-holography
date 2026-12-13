"""Enclose early readings by direct interval rotation in each two-word pair."""

from itertools import permutations
import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext

from ...runner import check
from . import discrimination as study

data = json.loads(Path(study.__file__).with_suffix(".json").read_bytes())
iv = MPIntervalContext()
iv.dps = 40


def test_all_lines():
    check(study.read(), data)
    assert data["closest_frequency"] > 0.00929
    assert [t["issuers"] for t in data["first_lines"]] == [103261, 103261, 61331, 61331]


def test_tied_resolutions():
    import numpy as np

    upper = data["upper"]["readings"]["4"]["probabilities"]
    for perturb in (-1e-14, 1e-14):
        readings = np.array(upper[1::2])
        readings[2] += perturb
        gap = study.spacing(readings, 2, 1)
        assert gap["nearest"] == [9, 5]
        assert gap["also_nearest"] == [[11, 7]]
        assert gap["min_gap"] == min(readings[2]-readings[4], readings[3]-readings[5])
    assert study.spacing(np.array([0., .1, .201]))["nearest"] == [0, 1]
    assert "also_nearest" not in study.spacing(np.array([0., .1, .201]))


def swap(w, j):
    u = list(w)
    u[0], u[j] = u[j], u[0]
    return tuple(u)


def test_intervals():
    source = json.loads((study.long.HERE / "long_13952.json").read_bytes())
    g = iv.pi / 4
    record = {}
    for n in range(12):
        t = source["panels"][f"panel_{n:02d}"]
        a = 5 if t["charge_A"] else 4
        h = t["write_AH"] - 3 * (a == 4)
        f = t["gate_reference"]
        v = {w: iv.mpc(int(w == (a, 9 - a, 0))) for w in permutations((0, 4, 5))}
        price = {
            w: iv.mpf((h + 3 * (w[1] == 5)) ** 2 + (f + 3 * (w[2] == 5)) ** 2) / 108
            for w in v
        }
        for j in range(1, 21):
            slot = 1 if (j % 2 == 1) == t["birth_first"] else 2
            out = {}
            for w, c in v.items():
                u = swap(w, slot)
                d = (price[w] - price[u]) / 2
                r = iv.sqrt(g * g + d * d)
                out[w] = iv.exp(-iv.j * (price[w] - d + g)) * (
                    iv.cos(r) * c - iv.j * iv.sin(r) / r * (d * c - g * v[u])
                )
            v = out
            lower = sum(abs(c) ** 2 for w, c in v.items() if w[2] == 5)
            upper = sum(abs(c) ** 2 for w, c in v.items() if w[2] == 4)
            odd = sum(abs(c - v[swap(w, 2)]) ** 2 for w, c in v.items()) / 4
            for name, value in (
                ("lower", lower),
                ("occupied", lower + upper),
                ("upper", upper),
                ("odd_AB", odd),
            ):
                table = data[name]["readings"]
                if str(j) in table:
                    assert abs(value - table[str(j)]["probabilities"][n]) < 1e-12
                    record.setdefault((name, j), []).append(value)
    for label, margin in (
        (("odd_AB", 3), ".00251"),
        (("lower", 4), ".000134"),
        (("lower", 6), ".00367"),
        (("upper", 20), ".02379"),
    ):
        z = record[label]
        for i, x in enumerate(z):
            for j, y in enumerate(z[:i]):
                assert abs(x - y) > iv.mpf(margin)
                if label == ("lower", 4) and i % 2 == j % 2:
                    assert abs(x - y) > iv.mpf(".00489" if i % 2 else ".01460")
