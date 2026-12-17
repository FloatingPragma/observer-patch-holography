"""Predict both third stops from earlier local signs and one composite tour."""

import json
from cmath import phase
from itertools import pairwise
from math import exp

import numpy as np

from . import seam_ruler as base
from .registration import HERE, digest

INPUT = HERE / "seam_return_signs.json"
UNIT = base.ERR


def signed(triple):
    ref, a, b = map(base.field, triple)
    if abs(phase(a * b / ref**2)) > 7e-6:
        raise ValueError("Reversed circuit")
    return phase(a / b) / 2


def decode(tours, panel, cal):
    zero, one = panel["clock"]
    a, b = cal["passive"]
    elapsed = base.ct.difference(one, zero) / base.ct.difference(b, a)
    if not (0.99 < elapsed.lo <= 1 <= elapsed.hi < 1.01):
        raise ValueError("Passive pilot")
    edge_rows = []
    values = []
    edges = set()
    signs = [set(pairwise(p + p[:1])) for p in tours]
    for rec in panel["receipts"]:
        i, j = rec["edge"]
        edges.add(tuple(sorted((i, j))))
        row = np.array([int((j, i) in p) - int((i, j) in p) for p in signs])
        gain = signed(rec["start"]) * row[rec["pilot"]]
        if gain < 0.105:
            raise ValueError("Unit calibration")
        edge_rows.append(row)
        values.append(signed(rec["next"]) / gain)
    V = np.array(edge_rows)
    if len(edges) != 41 or len(V) != 41 or any(abs(V).sum(axis=0) != 6):
        raise ValueError("Circuit coverage")
    if max(map(abs, values)) > 1.1:
        raise ValueError("Outside error budget")
    return V, np.array(values)


def earlier(records):
    cal = records["calibration"]
    zero, one = cal["passive"]
    marks = []
    for step in records["series"]:
        t = base.ct.difference(step["clock"], zero) / base.ct.difference(one, zero)
        indices = [i for i in range(4) if t.lo <= i <= t.hi]
        if len(indices) != 1:
            raise ValueError("Late registration")
        marks.append(indices[0])
    if set(marks) != set(range(4)):
        raise ValueError("Clock ordering")
    # Deliberately stop before looking at the third circuit readings.
    ordered = [records["series"][marks.index(i)] for i in range(4)]

    def raw(step):
        return np.array([signed([step["blank"], x, z]) for x, z in step["circuits"]])

    a, b, c = map(raw, ordered[:3])
    g = np.ptp(a) / 2
    if g < 0.105 or max(abs(np.r_[a, b, c])) > 1.1 * g:
        raise ValueError("Earlier gain")
    return np.array([a, b, c]) / g, lambda: raw(ordered[3]) / g


def infer(K, first):
    u = np.rint(first[0]).astype(int)
    if max(abs(first[0] - u)) > UNIT or sorted(u) != [-1] + 8 * [0] + [1]:
        raise ValueError("Initial pair")
    # Certify ||K^-1||_infty < .678 with an exact integer witness.
    L = np.rint(np.linalg.inv(K) * 10**7).astype(np.int64)
    defect = abs(L @ K - 10**7 * np.eye(len(K), dtype=np.int64)).sum(axis=1).max()
    if not 1000 * abs(L).sum(axis=1).max() < 678 * (10**7 - defect):
        raise ValueError("Inverse bound")
    n = K @ u
    g = K @ u / 9
    h = K @ n / 81
    if max(abs(u - first[1] - g)) > UNIT or 2 * 0.678 * UNIT >= 1 / 18:
        raise ValueError("First coefficient")
    if (
        max(abs(first[2] + 2 * u - 3 * first[1] - h)) > 4 * UNIT
        or 8 * 0.678 * UNIT >= 1 / 162
    ):
        raise ValueError("Second coefficient")
    return u, g, h, n - 7 * u


def forecast(tours, first, V, one, laps):
    K = V.T @ V
    u, g, h, q = infer(K, first)
    if (abs(q).sum(), max(abs(q))) != (6, 1):
        raise ValueError("Six laps")
    sign = int(np.dot(q, laps)) // 6
    if abs(sign) != 1 or not np.array_equal(q, sign * np.array(laps)):
        raise ValueError("Composite orientation")
    # S^2 delta = V K u /81. Subtract the two central laps before driving.
    moment = V.T @ (V @ q - sign * one)
    pred = u - 6 * g + (5 - 7 / 9) * h - moment / 81
    keys = list(range(len(tours)))
    return {
        "prediction": pred.tolist(),
        "laps": q.tolist(),
        "unit_response": u.tolist(),
        "second_moment": h.tolist(),
        "composite_loss": moment.tolist(),
        "tour_order": keys,
    }


def make():
    source = json.loads(INPUT.read_bytes())
    data = json.loads(base.INPUT.read_bytes())
    assert source["earlier_receipt"] == digest(base.INPUT)
    assert source["manifest_sha256"] == data["manifest_sha256"]
    assert source["trials"] == data["trials"] == base.cm.N
    panels = []
    later = []
    for panel, old in zip(source["panels"], data["receivers"], strict=True):
        assert panel["home"] == old["home"]
        V, one = decode(data["tours"], panel, old["calibration"])
        before, unseal = earlier(old)
        out = forecast(data["tours"], before, V, one, source["laps"])
        panels.append({"home": panel["home"], **out})
        later.append(unseal)
    tol = UNIT * (1 + 6 / 81)
    for result, pull in zip(panels, later, strict=True):
        actual = pull()
        pred = np.asarray(result["prediction"])
        err = abs(pred - actual)
        if max(err) > tol:
            raise ValueError("Third stop")
        result["max_error"] = float(max(err))
        result["third"] = actual.tolist()
    return {
        "sha256": digest(INPUT),
        "earlier": digest(base.INPUT),
        "manifest_sha256": source["manifest_sha256"],
        "per_bin_union": 2
        * 22000
        * exp(-2 * source["trials"] * (base.jp.EPS - 1e-12) ** 2),
        "allowance": tol,
        "opposite_error": float(max(abs(np.add(*(r["prediction"] for r in panels))))),
        "panels": panels,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
