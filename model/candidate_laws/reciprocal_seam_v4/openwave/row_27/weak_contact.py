"""One marked contact on each release, with neither replacement nor prior marks."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import asin, pi, sqrt
from pathlib import Path

import numpy as np

from . import contact_ruler as c
from ..row_26 import phase_capacity as pc

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
EPS = Q(1, 500)
Z = 2 * c.MATCH.astype(float) - 1


def chi(x):
    return np.log(3) + pc.entropy(pc.b.discarded(x, 0)) - pc.entropy(x)


def branch(x, i, j, u, eps, check=False):
    data = []
    for s in (1, -1):
        v = (1 + s * eps * Z[i]) / np.sqrt(2 * (1 + eps * eps))
        y = v[:, None] * x * v
        weight = y.trace().real
        z = u @ y @ u.conj().T
        mask = Z[j] == s
        item = [weight, y.diagonal().real[mask].sum(), z.diagonal().real[mask].sum()]
        if check:
            item.append(chi(y / weight))
        data.append(item)
    return np.array(data)


def estimate(data, eps):
    before, after = data[:, 1:3].sum(axis=0)
    gain = 2 * eps / (1 + eps**2)
    return (after - before) / (gain / 2 + 0.5 - before)


def limits(err):
    dc = err * (1 + EPS**2) / EPS
    dp = 3 * dc / (2 * (Q(8159, 10000) - dc))
    dt = 4 * asin(sqrt(0.5 + float(dp))) / pi - 1
    return dict(raw_error=str(err), delta_p=str(dp), ratio_floor=(1 - dt) / (1 + dt))


def pack(a):
    return np.rint(np.asarray(a) * UNIT).astype(int).tolist()


def read():
    meta, cases = pc.samples()
    raw = pc.OUT.read_bytes()
    rec = json.loads(raw)
    assert meta["chart"] == rec["chart"] == c.shared_relays.preparation(4)
    _, gates = pc.b.sr.inputs()
    out = {}
    for label in ("A", "B"):
        initial = cases[label]
        base = chi(initial)
        assert (
            abs(base - rec["results"][label]["full_information"] / rec["unit"]) < 1e-10
        )
        readings = []
        for k in range(4):
            i, j = (1, 0) if k == 0 else (k, k + 1)
            x = initial if k % 2 == 0 else gates[0] @ initial @ gates[0].conj().T
            u = gates[k % 2]
            c0 = (Z[i] * Z[j]) @ x.diagonal().real
            assert 0.18408 < c0 < 0.18409 and abs(chi(x) - base) < 1e-10
            data = branch(x, i, j, u, float(EPS), True)
            strong = branch(x, i, j, u, 1.0)
            assert abs(estimate(data, float(EPS)) - 0.5) < 1e-10
            assert abs(estimate(strong, 1) - 0.5) < 1e-12
            readings.append(
                dict(i=i, j=j, precontact=pack(c0), weak=pack(data), sharp=pack(strong))
            )
        out[label] = dict(information=pack(base), links=readings)
    a, b = (out[k]["information"] / UNIT for k in ("A", "B"))
    g = 2 * EPS / (1 + EPS**2)
    return dict(
        **meta,
        phase_capacity_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        eps=str(EPS),
        signs=[1, -1],
        columns=["weight", "same_before", "same_after", "weak_only_information"],
        releases=out,
        assumed_areal_ratio=sqrt(b / a),
        shift_in_same_after_if_first_link_rescaled=round(
            float(g)
            * (1 - out["B"]["links"][0]["precontact"] / UNIT)
            * np.sin(pi / 2 * (sqrt(b / a) - 1))
            / 4,
            14,
        ),
        precision=[limits(Q(1, 10**n)) for n in (6, 8)],
        measured_radius=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
