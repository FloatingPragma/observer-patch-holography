"""No chart, mode, cost or weight is needed by the recoil inverse."""

import json
from math import sqrt, sin
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.recoil_mass import (
    measure as m,
)


def data():
    return json.loads((m.HERE / "readings.json").read_bytes())


def test_recoil_inversion():
    for a, b in ((0.55, 0.13), (0.13, 0.55), (0.5, 0.5), (0.25, 0.25)):
        p = np.array([1 / 3, 1 / 3, 1 / 6, 1 / 6])
        x = np.array([a, -a, b, -b]) * sqrt(3) / 6
        N = m.N

        def bank(y):
            ks = np.rint(N * y[:3]).astype(int).tolist()
            return ks + [N - sum(ks)]

        found = m.infer([bank(p + x), bank(p - x)])
        lo, hi = found["mobility"]
        assert lo < (a + 4 * b) / 12 < hi
        low, high = found["velocity"]
        assert low < m.ELL * (a * sin(m.HELD) + 2 * b * sin(2 * m.HELD)) < high


def test_held_and_controls():
    r = data()
    out = {(row["width"], row["tag"]): row for row in r["rows"]}
    for row in r["rows"]:
        info = m.infer(row["counts"])
        lo, hi = info["mass"]
        assert lo < 1 / row["previous_phase_mobility"] < hi
        signed = row["held_signed_bins"]
        assert sum(signed) == 0
        obs = sum(n * (k - 24) * m.ELL for k, n in enumerate(signed)) / (
            2 * m.TAU * m.COPIES
        )
        assert abs(obs - row["held_observed"]) < 1.0e-9
        a, b = info["velocity"]
        assert (
            a - m.READ - m.TAYLOR - 2 * m.BIAS
            < obs
            < b + m.READ + m.TAYLOR + 2 * m.BIAS
        )

    def mass(name, w=5.25):
        return out[w, name]["recovered"]["mass"]

    assert mass("vacancy")[1] < mass("colour")[0]
    assert mass("colour")[1] < mass("lower")[0]
    assert mass("lower")[1] < mass("lower", 2.25)[0]
    assert max(mass("lower")[0], mass("double")[0]) < min(
        mass("lower")[1], mass("double")[1]
    )
    assert m.infer(r["dephased"]["counts"])["mass"] is None
