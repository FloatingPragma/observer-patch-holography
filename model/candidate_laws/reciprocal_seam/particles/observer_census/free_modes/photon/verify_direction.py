"""Separate face recurrence and oscillator metric for the two receiver tests."""

from fractions import Fraction as Q
import json
from math import exp, sinh, sqrt
from pathlib import Path
import numpy as np
from scipy.linalg import sqrtm
from camera import load_chart, need


def verify():
    source = json.loads(Path(__file__).with_name("direction.json").read_text())
    capture = json.loads(Path(__file__).with_name("capture.json").read_text())
    chart, _, faces, start = load_chart()
    need(
        chart["manifest_sha256"]
        == source["manifest_sha256"]
        == capture["manifest_sha256"],
        "Run",
    )
    need(
        start == source["source"] == capture["source"]
        and source["comparison"] == capture["comparison"] == 13,
        "Source",
    )

    # Dot products of oriented rings, including every disconnected component.
    def ring(f):
        return set(zip(f, f[1:] + f[:1]))

    forward = [ring(f) for f in faces]
    backward = [ring(f[::-1]) for f in faces]
    K = np.array(
        [[len(r & t) - len(r & u) for t, u in zip(forward, backward)] for r in forward]
    )
    j = source["receiver"]
    need(list(faces[j]) == source["stations"] == capture["stations"], "Receiver")
    # If x is electric face potential and y magnetic, track 9^t x,9^t y.
    x = np.zeros(len(K), dtype=object)
    x[start] = 3
    y = x * 0
    for _ in range(13):
        y = 9 * y - 3 * (K @ x)
        x = 9 * x + y // 3
    magnetic = Q(y[j], 9**13)
    need(magnetic == Q(source["magnetic_contrast"]), "Magnetic sum")
    phase = 3 * magnetic / 18
    for key, scale in zip(
        ["red", "green", "blue", "determinant", "upper", "lower"],
        [Q(1, 3)] * 3 + [1, 0, -1],
    ):
        item = source["meters"][key]
        lo, hi = item["phase_interval"]
        need(
            lo <= phase * scale <= hi and phase * scale == Q(item["phase"]), "Analyzer"
        )
    # Positive square root, no mode matching or complex propagation phases.
    N = sqrtm(K - K @ K / 36)
    need(np.isrealobj(N) and np.linalg.eigvalsh(N).min() > 0, "Metric")
    W = np.linalg.solve(N, K)
    m = W[start, start] / 4
    s = W[j, j] / 4
    a = x.astype(float) / 9**13
    b = y.astype(float) / 9**13
    g = -(N @ a - W @ (b - K @ a / 6) / 6 + 1j * b)[j] / 12
    t = abs(g) ** 2 / m
    need(abs(g - complex(*capture["overlap"])) < 1e-11, "Overlap")
    counts = capture["counts"]
    rates = dict(
        selected=exp(-s) * abs(np.sinh(g)) ** 2 / sinh(m),
        one_reference=exp(-s) * t,
        perpendicular_to_source=exp(-s) * (s - t),
        marked_detector_blank=exp(-s) / 2,
    )
    for name, rate in rates.items():
        lo, hi = counts[name]["interval"]
        need(
            lo <= rate <= hi and abs(rate - counts[name]["predicted"]) < 1e-11,
            "Return rate",
        )
    for label, w in [("packet", t), ("unrestricted", s)]:
        lo = counts["selected"]["interval"][0]
        p = capture["one_lower_" + label]

        def envelope(q):
            return exp(-s) * (sqrt(q * w) + sqrt((1 - q) * (sinh(w) - w))) ** 2

        need(abs(envelope(p) - lo) < 1e-11 and envelope(p - 1e-6) < lo, "Inverse")
        print(label, p)
    print("Phase", phase, "receiver overlap", g)


if __name__ == "__main__":
    verify()
