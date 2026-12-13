"""Transfer checks with exact arithmetic on the measured port banks."""

from fractions import Fraction as F
import json
from pathlib import Path

from ...runner import check
from . import split_phase as t

HERE = Path(t.__file__).parent
DATA = json.loads((HERE / "split_phase.json").read_bytes())
SCORES = json.loads((HERE / "phase_witness.json").read_bytes())
PORTS = json.loads(t.scores.SOURCE.read_bytes())
KEYS = ("compact_split", "compact_split_long")


def test_replay():
    check(t.read(), DATA)
    assert all(
        0 <= q <= p
        for arm in DATA["plus"]
        for p, q in zip(DATA["higher"], arm, strict=True)
    )
    earlier = json.loads((HERE / "rank_gap.json").read_bytes())["free"]["20"]["higher"]
    for p, q in zip(DATA["higher"], earlier["frequencies_1e8"], strict=True):
        assert abs(1000 * q - p) <= 500


def flagged(key, index):
    g = SCORES[key]
    base = DATA["higher"][index]
    assert base > 19 * 10**8
    return F(
        sum(t * (2 * arm[index] - base) for t, arm in zip(g["weights"], DATA["plus"])),
        base * g["weight_sum"],
    )


def initial(key, index):
    g = SCORES[key]
    p = PORTS["unit"]
    settings = sum(PORTS["sweep_ports"], [])
    return F(
        sum(t * (2 * h[index][index] - p) for t, h in zip(g["weights"], settings)),
        p * g["weight_sum"],
    )


def test_classification_and_two_score_overlap():
    # 1e-9 on every flag frequency. Include numerator and denominator errors.
    eps = F(22, 10**8)
    assert F(4, 19 * 10**6 - 1) < eps
    assert F(2, PORTS["unit"]) < eps
    for key in KEYS:
        for i in range(6):
            assert flagged(key, i) - eps > F(
                SCORES[key]["adverse_lower_upper"][0], SCORES["unit"]
            )
    for i in range(6):
        assert flagged("neutral_positive", i) - eps > F(54582, 10**7)
    # The compact point lies inside with a disk of radius 0.00015.
    a, b, c = [tuple(flagged(k, i) for k in KEYS) for i in range(3)]
    p = tuple(initial(k, 5) for k in KEYS)
    direction = []
    for x, y in ((a, b), (b, c), (c, a)):
        u, v = y[0] - x[0], y[1] - x[1]
        area = u * (p[1] - x[1]) - v * (p[0] - x[0])
        assert area**2 > F(15, 100000) ** 2 * (u * u + v * v)
        direction.append(area > 0)
    assert all(direction) or not any(direction)
    assert 4 * eps < F(15, 100000)


# Fixed after inspecting the failure above. Signed mean normalized by the
# absolute sum, with settings Re then Im for each successive delay.
EXTENDED = [
    64,
    -652,
    -223,
    -377,
    2446,
    1380,
    806,
    14,
    0,
    995,
    5915,
    2875,
    11935,
    8055,
    0,
    0,
    4797,
    3962,
    -6381,
    2016,
    -3655,
    -4345,
    455,
    3546,
    -8874,
    -1231,
    2548,
    -377,
    -299,
    2118,
    0,
    1182,
    0,
    -2595,
    -8600,
    -3223,
    -2237,
    -1408,
    0,
    -414,
]


def test_recalibration_for_two_split_families():
    import sympy as sp
    from itertools import combinations

    ab = t.scores.calibrated(PORTS["sweep_ports"])
    bounds = t.scores.score(ab, (t.scores.C, t.scores.D), EXTENDED, 19066, 14911)
    assert bounds["adverse_lower_upper"] == [19048, 14959]
    p = DATA["higher"]
    weight = sum(map(abs, EXTENDED))
    # Test .00150 B - H > 8e-8 I via the 36 raw settings.
    den = weight * 10000
    values = [
        15 * weight * u
        - 10000 * sum(w * (2 * v - u) for w, v in zip(EXTENDED, z, strict=True))
        for u, z in zip(p, zip(*DATA["plus"], strict=True), strict=True)
    ]
    h = sp.diag(*[2 * x for x in values[:6]])
    for k, (i, j) in enumerate(combinations(range(6), 2)):
        a, b = values[6 + 2 * k : 8 + 2 * k]
        g = values[i] + values[j]
        h[i, j] = (2 * a - g) + sp.I * (g - 2 * b)
        h[j, i] = sp.conjugate(h[i, j])
    h -= 2 * den * (DATA["unit"] * 8 // 10**8) * sp.eye(6)
    for i in range(1, 7):
        assert h[:i, :i].det(method="domain-ge") > 0
    assert 16 * (3 + F(15, 10000)) < 80
