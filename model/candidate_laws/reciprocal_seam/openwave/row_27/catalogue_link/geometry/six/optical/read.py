"""Two reciprocal comparisons in each transverse direction on the powered rig."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from sympy import Matrix, ones

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump.strain.scale import (
    read as scale,
)

HERE = Path(__file__).resolve().parent
SEND = [21, 14, 41]
RECEIVE = [17, 35, 52]
D = Matrix([[-1, 1, 0], [-1, 0, 1]])


def certificate():
    # A weighted first moment of the *signed* signal, after dividing out
    # the leading tap. Every subsequent normalized tap has magnitude < 214.
    z = Q(1, 10000)
    tail = 214 * z * z / (1 - z)
    floor = 1 - 4 * z - tail
    moment = (214 * z * (2 - z) / (1 - z) ** 2 + 4 * (4 * z + tail)) / floor
    unit = Q(1, 25000)
    fit = 5 * 171 * unit / (1 - 171 * unit)
    entry = 4 * (moment + fit)
    target = Q(19, 18)
    assert floor > 0 and moment < Q(46, 1000) and fit < Q(35, 1000)
    assert entry < Q(1, 3) and target * (target - 2 * entry) > Q(2, 5)
    return {
        k: str(v)
        for k, v in dict(
            discount=z,
            normalized_signal_floor=floor,
            tail_error=moment,
            unit_mean_error=unit,
            ratio_error=fit,
            mixed_error=entry,
            determinant_floor=target * (target - 2 * entry),
        ).items()
    }


def run(full=False):
    src = scale.run(full, six=True)
    assert src == json.loads((scale.HERE / "six.json").read_bytes())
    _, p, C, stock, cuts = scale.hand.charts(False)
    _, _, A = scale.pump.chart()
    stock.update(scale.NEW)
    stock.update({1578: 5, 1589: 1, 1597: 1, 1599: 1, 1240: 1, 1234: 4})
    edges = [(t[0] - scale.pump.BASE, t[3] - scale.pump.BASE) for t in p["taps"]]
    hands = {x for group, _ in cuts for k in group for x in edges[k]}
    taps = SEND + RECEIVE
    owners = {x for k in taps for x in edges[k]}
    assert len(owners) == 12 and not owners & hands
    sites = []
    for k in taps:
        i, j = edges[k]
        step = scale.pump.r.swap_term(stock[i], stock[j])
        f = p["right"][k]
        assert step.flux and p["left"][k] == 2 and f >= 0
        assert C[k, 2] == 1 and C[k, f] == -1 and C[k, 0] == C[k, 1] == 0
        sites.append([k, i, j, p["ids"][f], int(step.flux)])

    # Only rows of K at our six stations are needed, all observed on both sides.
    rows = C[taps, :] * A.inv() * C.T
    first = -rows[:, taps] / 9
    second = 3 * first + rows * rows.T / 81
    assert first == first.T and second == second.T
    assert first[:3, 3:] == -ones(3) / 171
    h = -171 * second[:3, 3:]
    assert all(abs(x) <= 4 for x in h)
    mixed = D * h * D.T
    assert mixed == Matrix.eye(2) * Q(19, 18)
    faces = [p["right"][k] for k in taps]
    bridges = C[:, faces[:3]].T * C[:, faces[3:]]
    assert bridges == Matrix.diag(0, -1, -1)
    assert [A[i, i] for i in faces] == [1, 1, 1, 1, 2, 2]

    def strings(m):
        return [[str(x) for x in row] for row in m.tolist()]

    return {
        **{k: src[k] for k in ("release", "run", "manifest_sha256", "clock_rates")},
        "site_columns": ["tap", "from", "to", "private_face", "write"],
        "send_then_receive": sites,
        "first_per_unit": "-1/171",
        "second_per_unit": strings(second[:3, 3:]),
        "second_over_first": strings(h),
        "reciprocal": True,
        "mixed": strings(mixed),
        "determinant": str(mixed.det()),
        "discounted_moment": certificate(),
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = run(args.full)
    if args.verify:
        assert data == json.loads((HERE / "readings.json").read_text())
        print("Verified the reciprocal timing comparison.")
    else:
        print(json.dumps(data, indent=2))
