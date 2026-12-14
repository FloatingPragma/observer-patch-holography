"""Translate a lower before or after release on the 200-holder guide."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..threshold_readout import charge_detuning as z

m = z.m
OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10


def ports(x, y):
    """Shift the last coordinate of x two sites left, then compare with y.
    Invalid destinations get a distinct flag. They still count half at either port.
    """
    overlap = np.vdot(x[..., 2:], y[..., :-2])
    return (
        np.rint(UNIT * (1 + np.array([overlap.real, overlap.imag])) / 2)
        .astype(int)
        .tolist()
    )


def flight(p, q, layers, winding):
    v = np.outer(p, q)
    assert abs(np.diag(v)).max() == 0
    prefix = m.p.step.schedule(layers, len(p) - 1)[2]
    for g in prefix[::-1]:
        m.layer(v, g, True)
    for _ in range(m.STOP):
        for g in layers:
            z.visit(v, g, 8 * winding * z.CHI)
    for g in prefix:
        m.layer(v, g)
    assert abs(np.linalg.norm(v) - 1) < 1e-11
    return v


def neutral(p, q):
    """Two independent singles and one identical pair launch."""
    i, j = m.p.coordinates(2)
    w = np.zeros((len(p), len(p)), complex)
    w[i, j] = w[j, i] = m.p.flight(p[i] * q[j], 2, m.STOP) / np.sqrt(2)
    a, b = [m.p.flight(v, 1, m.STOP) for v in (p, q)]
    return dict(pair=ports(w, w), probe=ports(a, a), lower=ports(b, b))


def predict(row):
    """Estimate charged terminal shift ports from neutral flights and the probe."""
    n = row["neutral"]
    p = np.asarray(row["balanced"]["probe"])
    return (np.asarray(n["pair"]) + (np.array(n["probe"]) + n["lower"]) / 2 - p) / UNIT


def read():
    def raw(module):
        return Path(module.__file__).with_suffix(".json").read_bytes()

    chart = m.p.step.wire(False)
    old = json.loads(raw(z))
    assert old["connected_sha256"] == sha256(raw(m)).hexdigest()
    assert json.loads(raw(m))["guide_sha256"] == sha256(raw(m.p.step)).hexdigest()
    assert chart["manifest_sha256"] == old["manifest_sha256"]
    assert chart["layers"] == json.loads(raw(m.p.step))["layers"]
    rows = {}
    for d in z.SETTINGS:
        p, q = m.prepare(d, 46)
        assert not q[:2].any() and not (p[:-2] * q[2:]).any()
        trial = dict(initial=ports(q, q), neutral=neutral(p, q))
        for key, u in [("balanced", 0), ("positive", 1), ("negative", -1)]:
            x = flight(p, q, chart["layers"], u)
            y = flight(p, np.roll(q, -2), chart["layers"], u)
            crossing = float(np.linalg.norm(np.tril(x, -1)) ** 2)
            assert abs(crossing - old["tests"][str(d)][key]["lower_left"]) < 1e-11
            trial[key] = dict(
                lower=ports(x, x),
                probe=ports(x.T, x.T),
                early_late=ports(x, y),
                address=round(float(m.EDGE @ np.sum(abs(x) ** 2, axis=0) / 199) * UNIT),
            )
        rows[str(d)] = trial
    return dict(
        release=chart["release"],
        manifest_sha256=old["manifest_sha256"],
        charge_detuning_sha256=sha256(raw(z)).hexdigest(),
        matched_counts=len(chart["layers"]) * m.STOP,
        unit=UNIT,
        rows=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
