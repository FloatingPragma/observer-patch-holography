"""Direct stationary beat and recoil for a compact pair and two separated uppers."""

from hashlib import sha256
from itertools import combinations
import json
from math import asin, atan, cos, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ...research.free_records.box import cli
from . import gap_mass as gap

LEFT, RIGHT = 640, 1400
KICKS = (0, pi / 24, pi / 8, pi / 4, pi / 3)
Z = np.array([1, -1, 1j, -1j])


def parts(z):
    return [float(z.real), float(z.imag)]


def local(n, k, high=True):
    width = n + 4
    words = list(combinations(range(width), n))
    t = gap.inertia.parameter(n, abs(k) / 2, high)
    if k < 0:
        t = 1 - t
    mode = np.array([gap.inertia.study.amplitude(word, t) for word in words])
    mode /= np.linalg.norm(mode)
    uniform = np.ones(len(mode)) / sqrt(len(mode))
    x = words.index(tuple(range(2, n + 2)))
    y = words.index(tuple(range(4, n + 4)))
    after = gap.inertia.sweep(np.column_stack([mode, uniform]), words, width)
    assert abs(after[x, 1] - uniform[x]) < 1e-13
    return [mode[x], mode[y], after[x, 0]], [uniform[x], uniform[y], after[x, 1]]


def branch(n, k, high=True):
    return 2 * atan(1 / n) + (1 if high else -1) * 2 * asin(
        cos(k / 2) / sqrt(n * n + 1)
    )


def meter(n, k, high=True):
    # Actual banks for uniform + z times the nominated mode.
    r = gap.inertia.readout(n, abs(k) / 2, high)
    values = np.array(r["probabilities"]) * r["scale_squared"]
    v = values @ Z.conj() / 4
    assert abs(v[1] / v[0] - np.exp(1j * abs(k))) < 1e-12
    e = abs(float(np.angle(v[2] / v[0])))
    measured_k = float(np.angle(v[1] / v[0]))
    inferred = (cos(e / 2) + (1 if high else -1) * cos(measured_k / 2)) / sin(e / 2)
    assert abs(inferred - n) < 1e-10
    return dict(
        order=inferred,
        phase=e,
        scale=r["scale_squared"],
        frequencies=r["probabilities"],
        visibility=float(abs(v[0])),
        cell=parts(v[1] / v[0]),
        sweep=parts(v[2] / v[0]),
    )


def sign(pair, far):
    p = abs(pair + np.array([1, 1j])[:, None] * far * np.array([1, -1])) ** 2 / 4
    assert np.all(p.sum(axis=1) <= 1)
    return complex(*(p[:, 0] - p[:, 1])), p.tolist()


def comparison(k):
    a, _ = local(2, k)
    single, _ = local(1, k / 2)
    split = np.square(single)
    before, first = sign(a[0], split[0])
    after, second = sign(a[2], split[2])
    ratio = after / before
    expected = branch(2, k) - 2 * branch(1, k / 2)
    assert abs(ratio - np.exp(-1j * expected)) < 1e-12
    assert abs(abs(after) - abs(before)) < 1e-13
    assert abs(before) > 0.062
    return dict(
        k=k,
        before=first,
        after=second,
        visibility=float(abs(before)),
        ratio=parts(ratio),
        gap=float(-np.angle(ratio)),
    )


def read(mounted=False):
    if mounted:
        raise ValueError("Use the deposited guide")
    path = gap.guide.HERE
    raw = (path / "guide.json").read_bytes()
    doc = json.loads(raw)
    identity = (path / "receipts/level202-r13952/manifest.json").read_bytes()
    assert sha256(identity).hexdigest() == doc["manifest_sha256"] == gap.guide.PIN
    layout = gap.guide.schedule(doc["source_offsets"], doc["priorities"])
    assert layout == doc["schedule"] and layout["sweep_counts"] == 7
    assert layout["first_parity"] == 0 and LEFT % 2 == RIGHT % 2 == 0
    source = Path(gap.__file__).with_suffix(".json").read_bytes()
    earlier = json.loads(source)
    assert earlier["guide_sha256"] == sha256(raw).hexdigest()
    rows = []
    for k in KICKS:
        upper = meter(2, k)
        one = meter(1, k / 2)
        three = meter(3, k)
        extra = {}
        if k:
            extra["low_pair"] = meter(2, k, False)
        if k in gap.KICKS:
            arm = (
                earlier["stationary"]
                if not k
                else next(row for row in earlier["moving_reference"] if row["k"] == k)
            )
            triple = -float(np.angle(complex(*three["sweep"])))
            extra["D_minus_R"] = arm["gap"]
            extra["triple_gap"] = triple
            extra["difference"] = arm["gap"] - triple
            assert (
                abs(extra["difference"]) < 1e-13
                if not k
                else extra["difference"] > 0.03
            )
        direct = comparison(k)
        if k:
            extra["negative_kick"] = comparison(-k)
        assert (
            abs(
                complex(*upper["sweep"]) / complex(*one["sweep"]) ** 2
                - complex(*direct["ratio"])
            )
            < 1e-12
        )
        rows.append(
            dict(k=k, compact=upper, one=one, trio=three, direct=direct, **extra)
        )
    error = 5e-6
    drift_error = 4 * asin(2 * sqrt(2) * error / 0.062)
    assert rows[-1]["direct"]["gap"] - rows[0]["direct"]["gap"] > 2 * drift_error
    assert min(t["trio"]["visibility"] for t in rows) > 0.056
    line_error = 2 * (asin(2 * error / 0.056) + asin(2 * error / 0.0029))
    return dict(
        frequency_error=error,
        drift_error=drift_error,
        degenerate_line_error=line_error,
        curvature_compact=-0.25,
        curvature_split=-0.25,
        release=json.loads(identity)["release"],
        manifest_sha256=gap.guide.PIN,
        guide_sha256=sha256(raw).hexdigest(),
        previous_sha256=sha256(source).hexdigest(),
        first=LEFT,
        second=RIGHT,
        holders_left=doc["source_offsets"][LEFT : LEFT + 7],
        holders_right=doc["source_offsets"][RIGHT : RIGHT + 5],
        trials=rows,
        rest_energy=None,
        rest_mass=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
