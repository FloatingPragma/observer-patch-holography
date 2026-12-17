"""A signed comparison from D's returning pulses to two external electric records.

The readers use filtered electric changes, without a material label on any
trial. A separate calculation takes the signed mean difference through a
prepared regular Maxwell reconstruction. The tests have different support.
"""

import json
from fractions import Fraction as Q
from math import exp, pi

import numpy as np

from .registration import HERE, digest
from .sky_signal_train import UNIT, filter_row

FILES = [
    HERE / (name + ".json")
    for name in ("beam_probe", "beam_probe_contact", "phase_chart", "beam_field")
]
ERROR = 5e-6


def source(d):
    return Q(5, 6) - 9 * Q(d["D11"]) - 8 * Q(d["D16"])


def material(odd):
    # Spectral resolution of the 2x2 charged contact. Its two endpoints
    # cost g and g+e. The common scalar is needed for interference.
    g = pi / 4
    e = 1 / 108
    w, v = np.linalg.eigh([[g, -g], [-g, g + e]])
    a, t, b = (v @ np.diag(np.exp(-1j * w)) @ v.T).ravel()[[0, 1, 3]]
    q = abs(t) ** 2
    cross = np.real(np.conj(b) * np.exp(2j * e) * (1 - (1 + 1j) * odd))
    return q * q + q * abs(a) ** 2 * (1 + abs(b) ** 2 + 2 * cross)


def predicted(arm):
    chi = source(arm)
    return material(float(Q(1, 3) + Q(3, 4) * chi))


def signed(row):
    x, y, z = row
    return -9 * (x + 3 * y + z) / 16e6


def invert(d):
    table = {k: signed(row) for k, row in d["pilots"].items()}
    levels = sorted(table.values())
    gap = float(np.diff(levels).min())
    assert gap > 0.027
    hist = []
    for trial in d["trials"]:
        p = {}
        for x, y, z, count in trial:
            (tag,) = [k for k, v in table.items() if abs(v - signed([x, y, z])) < 4e-6]
            assert tag not in p
            p[tag] = count / 2**40
        assert set(p) == set("VHG") and sum(p.values()) == 1
        hist.append(p)
    rows = sorted(hist, key=lambda p: p["V"], reverse=True)
    order = [["hidden-", "blank", "hidden+"][rows.index(p)] for p in hist]
    assert all(
        abs(p["V"] - q["V"]) > 2 * ERROR
        for j, p in enumerate(hist)
        for q in hist[j + 1 :]
    )
    change = {k: rows[2][k] - rows[0][k] for k in "VHG"}
    delta = sum(table[k] * r for k, r in change.items())
    return {
        "standards": table,
        "least_gap": gap,
        "decoded": order,
        "occurrence": [1 - p["V"] for p in hist],
        "difference": change,
        "signed_change": delta,
    }


def sky(delta):
    # In the sign difference the common G vacancy cancels. Only H to V
    # remains. Orient its positive electric change from V toward H. Two
    # disjoint copies on each angular cell, separated by six steps along the second lattice direction.
    scans = []
    for n in [4, 8, 16, 32]:
        r = n * n
        a = ((0, 0), (1, 0))
        z = filter_row(
            n, a, {"local": ((0, 2), (1, 2)), "spare": ((2 * r, 0), (2 * r + 1, 0))}
        )
        axis = (np.arange(n) * 2 + 1) / n - 1
        s = float(np.sqrt(1 - axis**2).sum()) / (2 * pi)
        scans.append({"N": n, **{k: delta * s * (v[0] + v[6]) for k, v in z.items()}})
    return {
        "panels": scans,
        "limit": delta * UNIT / 4,
        "spare_limit": -delta * UNIT / (4 * np.e),
    }


def make():
    arms, check, chart, record = [json.loads(p.read_bytes()) for p in FILES]
    assert len({x["manifest_sha256"] for x in [arms, check, chart, record]}) == 1
    assert digest(FILES[2]) == record["chart"] and record["source"] == digest(FILES[1])
    assert check["parent_rates_sha256"] == arms["rates_sha256"]
    assert record["trials"] == 2**40 and record["bins"] == 10**6
    arms = arms["arms"]
    names = ["hidden-", "blank", "hidden+"]
    rates = {k: predicted(arms[k]) for k in names}
    responses = {t: invert(r) for t, r in record["receivers"].items()}
    delta = rates["hidden+"] - rates["hidden-"]
    for j, k in enumerate(names):
        assert abs(rates[k] - check["records"][j][-1][0]) < 1e-12
    for lab in responses.values():
        assert lab["decoded"] == record["opened"]
        lab["residual"] = max(
            abs(rates[h] - p)
            for h, p in zip(record["opened"], lab["occurrence"], strict=True)
        )
        assert lab["residual"] < ERROR
        want = delta * lab["standards"]["H"]
        lab["forecast"] = want
        assert abs(lab["signed_change"] - want) < 2 * ERROR * sum(
            map(abs, lab["standards"].values())
        )
    return {
        "manifest_sha256": record["manifest_sha256"],
        "inputs": {p.name: digest(p) for p in FILES},
        "predicted": rates,
        "shift": delta,
        "error": ERROR,
        "failure_bound": 36 * exp(-2 * 2**40 * (ERROR - 2e-12) ** 2),
        "receivers": responses,
        "prepared_limit": sky(delta),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
