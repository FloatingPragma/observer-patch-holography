"""Read the original bridge and switching tests without using a persistence score."""

import argparse
from hashlib import sha256
import json
from math import hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ...runner import FILE, check
from ...source import check_chart

PIN = "06829f96655e3d1bc969d291b200e4948b64d119788e133bea93342918f0ce2a"
ONE = np.eye(3, dtype=complex)
X, Y, Z = ONE
A = ONE[[0, 2, 1]]
B = ONE[[1, 0, 2]]
C = (B @ A - A @ B) / (2j)
STARTS = {
    "x": X,
    "z": Z,
    "x+y": X + Y,
    "x+iy": X + 1j * Y,
    "x+iz": X + 1j * Z,
    "y+z": Y + Z,
    "y+iz": Y + 1j * Z,
}


def bridge_bound(p, r):
    """First output coherence from a stationary two-word comparison."""
    if p <= 0 or p >= 1:
        return 0.0
    return sqrt(max(0, p * (1 - p) - p * (1 - r) / (1 - p)))


def bridge(rate, monitor=False):
    def values(d):
        w = hypot(rate, d)
        p = (rate * sin(w) / w) ** 2
        return [p, 2 * p * (1 - p) if monitor else (rate * sin(2 * w) / w) ** 2]

    return dict(equal=values(0), biased=values(4 / 108))


def contact(r, s, z):
    # z multiplies the odd-even block. The even and odd probabilities are fixed.
    e, o = (ONE + s) / 2, (ONE - s) / 2
    return e @ r @ e + o @ r @ o + z * o @ r @ e + np.conj(z) * e @ r @ o


def row(a, b, v):
    r = np.outer(v, v.conj()) / np.vdot(v, v)
    end = contact(contact(r, A, a), B, b)

    def readings(w):
        values = [
            w[0, 0],
            w[1, 1],
            *(np.trace(d @ w) for d in (ONE - A, ONE - B, C, (A @ B + B @ A) / 2)),
        ]
        return np.real(values)

    return readings(r), readings(end)


def marked(where):
    v = STARTS["x+iy"] / sqrt(2)
    r = np.outer(v, v.conj())
    for name, swap in (("A", A), ("B", B)):
        r = contact(r, swap, -1j)
        if name in where:
            r = np.diag(np.diag(r))
    return float(r[0, 0].real)


def selected(a, b):
    before, after = row(a, b, X)
    _, held = row(a, b, STARTS["y+iz"])
    return dict(
        ordered=float(after[4]),
        remote=float(1 - held[0] - held[1]),
        drift_x=(after - before)[2:5].tolist(),
    )


def decode(coeff):
    wa, wb, c = coeff
    assert min(wa, wb) > 0 and c != 0
    return tuple((v - 1j * c) / (v + 1j * c) for v in (wb, wa))


def read():
    raw = FILE.read_bytes()
    assert sha256(raw).hexdigest() == PIN
    source = json.loads(raw)
    check(check_chart(False), source["source"])
    calibrated = {}
    for name in ("equal_price", "biased"):
        t = source[name]["readings"]
        p, r = t[1]["lower_at_16"], t[2]["lower_at_16"]
        assert [a["count"] for a in t[:3]] == [0, 1, 2]
        calibrated[name] = dict(
            first=p,
            second=r,
            coherence_floor=bridge_bound(p, r),
            monitored_ceiling=p * (2 - p),
        )
    trials = next(c["trials"] for c in source["cycles"] if c["tag"] == 2)
    data = {v["launch"]: (np.array(v["before"]), np.array(v["after"])) for v in trials}
    for source_id, name in [(0, "x"), (12, "z")]:
        s = next(
            c["readings"]
            for c in source["switching"]
            if c["source"] == source_id and c["stock"] == 2
        )
        signs = np.array(
            [
                [1 - a["swap_means"][0], 1 - a["swap_means"][1], a["ordered_sign"]]
                for a in s[:2]
            ]
        )
        if name == "x":
            np.testing.assert_allclose(
                signs, np.array(data[name])[:, 2:5], atol=1e-13, rtol=0
            )
        else:
            data[name] = tuple(np.pad(signs, ((0, 0), (2, 1))))
    changes = {k: (after - before)[2:5] for k, (before, after) in data.items()}
    sharp = np.array([changes["x"], changes["z"]])
    coeff = np.r_[np.linalg.solve(sharp[:, :2], -sharp[:, 2]), 1.0]
    a, b = decode(coeff)
    held = {k: float(v @ coeff) for k, v in changes.items() if k not in ("x", "z")}
    assert max(map(abs, held.values())) < 1e-12
    for k, (before, after) in data.items():
        predicted = np.array(row(a, b, STARTS[k]))
        keep = slice(2, 5) if k == "z" else slice(None)
        np.testing.assert_allclose(
            predicted[:, keep], np.array([before, after])[:, keep], atol=1e-12, rtol=0
        )
    pz = float(1 - data["y+iz"][1][:2].sum())
    ordered = float(data["x"][1][4])
    np.testing.assert_allclose(
        [1 - 2 * pz, 2 * ordered], [a.imag, b.imag], atol=1e-12, rtol=0
    )
    return dict(
        source_sha256=PIN,
        source=source["source"],
        bridge=calibrated,
        bridge_controls=dict(
            registered=bridge(pi / 4),
            whole_on_equal=bridge(pi / 2),
            idle_on_equal=bridge(pi),
            monitored=bridge(pi / 4, True),
        ),
        sharp_drifts=sharp.tolist(),
        weights=coeff.tolist(),
        held_residuals=held,
        odd_phases=[[float(u.real), float(u.imag)] for u in (a, b)],
        two_readings=dict(ordered=ordered, remote=pz),
        at_zero_on_x_iy={name: marked(name) for name in ("none", "A", "B", "AB")},
        colour_controls={
            k: selected(v, v)
            for k, v in [
                ("registered", -1j),
                ("hold", 1),
                ("whole", -1),
                ("fair", 0),
                ("reversed", 1j),
            ]
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    path = Path(__file__).with_suffix(".json")
    result = read()
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    check(result, json.loads(path.read_bytes()))
    print("Verified", path.name)
