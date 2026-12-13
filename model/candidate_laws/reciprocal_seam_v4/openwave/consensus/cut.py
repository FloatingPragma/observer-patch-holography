"""Two exchange cuts, two interior readers and one measured terminal alphabet."""

from math import atan2, cos, hypot, log, sin, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE, Sector
from ...research.observer_clock.action import source
from ...source import check_chart

EDGES = ((16, 12), (0, 16))
ORDER = (0, 16, 12)
CHI = 1 / PHASE_DENOMINATOR


def check_source(mounted=False):
    info = check_chart(mounted)
    chart = source.sphere_chart(
        f"level1-seed{source.SEED}", "registered", *source.archive(1)
    )
    for charged, charges, links in [
        (False, {0: 1, 16: 1, 12: 1, 3: -3}, (-1, -2)),
        (True, {0: 1, 3: 1, 4: 1, 5: -3}, (0, 0)),
    ]:
        e = source.potential_field(chart, charges)
        assert tuple(chart.reading(e, *pair) for pair in EDGES) == links
        for marker in (2, 3):
            s, idx = holder(charged, marker)
            for i, owner in enumerate(ORDER):
                f = e.copy()
                for (a, b), value in zip(EDGES, s.fluxes[idx[i]], strict=True):
                    f[chart.index[min(a, b), max(a, b)]] = value if a < b else -value
                assert all(
                    not sum(f[j] * sign for j, sign in col.items())
                    for col in chart.curl
                )
                expected = charges.copy()
                if charged:
                    expected.pop(0)
                    expected[owner] = 1
                assert {j: v for j, v in chart.divergence(f).items() if v} == expected
    return info


def holder(charged, marker=2):
    background = 0 if charged else 1
    s = Sector(
        EDGES,
        {0: marker, 16: background, 12: background},
        (0, 0) if charged else (-1, -2),
    )
    idx = [
        next(i for i, w in enumerate(s.words) if w[s.owners.index(o)] == marker)
        for o in ORDER
    ]
    return s, idx


def entropy(prob):
    return -sum(x * log(x) for x in prob if x > 0)


def charts(charged):
    """Pull both local phase scans back to launch. Test equality as operators."""
    s, idx = holder(charged)
    order = np.ix_(idx, idx)
    ua, ub = (expm(-1j * s._generator((j,))[order]) for j in (0, 1))
    half = CHI / 2 if charged else 0
    w = hypot(RATE, half)
    d = complex(cos(w), half * sin(w) / w)
    beta = RATE * sin(w) / w
    values = []
    for sign in (1, -1):
        pulse = np.diag([sign * 1j * d.conjugate() / abs(d), 1, 1])
        values.append(ub @ ua @ pulse)

    def effect(row):
        return np.outer(row.conj(), row)

    direct = effect((ua[0] - ua[1]) / sqrt(2))
    out = []
    for i in (0, 1):
        local = effect(ua[i])
        plus, minus = [effect(x[i]) for x in values]
        other = ((plus + minus) / 2 - abs(d) ** 2 * local) / beta**2
        cross = (-1) ** i * (plus - minus) / (4 * beta * abs(d))
        recovered = (local + other) / 2 - cross
        np.testing.assert_allclose(recovered, direct, rtol=0, atol=1e-13)
        if not charged:
            np.testing.assert_allclose([minus, plus][i], direct, rtol=0, atol=1e-13)
        out.append(recovered)
    return out


def stationary(w):
    uniform = np.ones((3, 3)) / 3
    rho = w * uniform + (1 - w) * (np.eye(3) - uniform) / 2
    s, idx = holder(False)
    order = np.ix_(idx, idx)
    for step in (0, 1):
        h = s._generator((step,))[order]
        np.testing.assert_allclose(h @ rho, rho @ h, atol=1e-14, rtol=0)
    return [float(np.trace(m @ rho).real) for m in charts(False)]


def read(t, charged):
    # Colour 2 and 3 histories are orthogonal and have the same operations.
    s, idx = holder(charged)
    order = np.ix_(idx, idx)
    ha, hb = (s._generator((j,))[order] for j in (0, 1))
    eye = np.eye(3)
    a, b = ((eye - eye[row][order]) / 2 for row in s.swaps)
    half = CHI / 2 if charged else 0
    w = hypot(RATE, half)
    delta = atan2(half * sin(w) / w, cos(w))
    x = cos(t) / sqrt(2)
    mid = np.array([x, sin(t) * np.exp(1j * delta), x])
    start = expm(1j * ha) @ mid
    end = expm(-1j * hb) @ mid
    odd = float(np.linalg.norm(b @ mid) ** 2)
    tip = x * x
    # (odd and background, even and background, even and 2, even and 3)
    joint = np.array([odd, 1 - odd - tip, tip / 2, tip / 2])
    sign = np.array([odd, 1 - odd])
    label = np.array([1 - tip, tip / 2, tip / 2])
    seq = np.array(
        [[np.linalg.norm(q @ p @ mid) ** 2 for q in (b, eye - b)] for p in (a, eye - a)]
    )
    cost = np.array([np.vdot(mid, h @ mid).real for h in (ha, hb)])
    return dict(
        delta=delta,
        sharp=abs(np.stack([start, mid, end])) ** 2,
        odd=odd,
        joint=joint,
        sign=sign,
        label=label,
        sequence=seq,
        cost=cost,
        sign_entropy=entropy(sign),
        tip_entropy=entropy(label),
        full_entropy=entropy(joint),
        sign_bound=entropy(sign) + sign[1] * log(3),
        tip_bound=entropy(label) + label[0] * log(2),
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", action="store_true")
    print(check_source(parser.parse_args().mounted)["manifest_sha256"])
    for w in (0, 1 / 3, 1):
        print("uniform weight", w, "recovered odd", stationary(w))
    for flag in (False, True):
        charts(flag)
        for t in (-0.1, 0, 0.1):
            print("charged", flag, "t", t, read(t, flag))
