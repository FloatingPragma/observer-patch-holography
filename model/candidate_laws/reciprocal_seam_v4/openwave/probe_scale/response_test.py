"""Independent two-word amplitudes and interval inversion of the deposited readings."""

from pathlib import Path
import json

from mpmath.ctx_iv import MPIntervalContext

from ...runner import check
from . import response

iv = MPIntervalContext()
iv.dps = 45
DATA = json.loads(Path(response.__file__).with_suffix(".json").read_bytes())
Q = (
    (iv.mpf(".5"), 1 / iv.sqrt(2), iv.mpf(".5")),
    (1 / iv.sqrt(2), 0, -1 / iv.sqrt(2)),
    (iv.mpf(".5"), -1 / iv.sqrt(2), iv.mpf(".5")),
)
CASES = ("registered", "moved", "short_control", "mixing_control")


def test_receipt():
    check(response.read(False), DATA)
    for row, mode in zip(DATA["neutral"], Q, strict=True):
        lam = 2 - 2 * iv.cos(iv.mpf(row["k"]))
        for v, o in zip(mode, row["odd"], strict=True):
            assert abs(lam * v * v / 2 - o) < 1e-13


def cost(u, i, name):
    e = [t + j - 4 * int(i < j) for j, t in enumerate(u, 1)]
    base = iv.mpf(sum(v * v for v in e))
    if name == "short_control":
        base += sum(a * b for a, b in zip(e, Q[-1], strict=True)) ** 2 / 4
    if name == "mixing_control":
        base += iv.mpf(e[1] ** 2) / 4
    return base / 108


def test_direct_rotation():
    g = iv.pi / 4
    for name in CASES:
        t = DATA[name]
        start = 1 if name != "moved" else 2
        for trial in [*t["training"], t["held"]]:
            for sign, label in ((1, "plus"), (-1, "minus")):
                u = [sign * x for x in trial["u"]]
                v = [cost(u, i, name) for i in range(4)]
                m = [None, 1, None]
                for j in (1, 0, 2):
                    d = (v[j + 1] - v[j]) * (1 if j >= start else -1)
                    w = iv.sqrt(g * g + d * d / 4)
                    stay = iv.cos(w) + iv.j * d * iv.sin(w) / (2 * w)
                    hop = iv.j * g * iv.sin(w) / w
                    p = m[j] * abs(hop) ** 2
                    o = m[j] * abs(hop - stay) ** 2 / 2
                    for exact, sim in zip((m[j], p, o), trial[label][j], strict=True):
                        assert abs(exact - sim) < 1e-13
                    if j == 1:
                        m[0], m[2] = (1 - p, p) if start == 1 else (p, 1 - p)


def test_bounded_errors():
    # Each recorded probability including the total on a pair may vary by 10 ppm.
    eps = iv.mpf("0.00001") * iv.mpf([-1, 1])
    gain = iv.mpf(["0.78528", "0.78552"])

    def estimate(row):
        m, p, o = [iv.mpf(z) + eps for z in row]
        return (m - 2 * o) / p

    for name in CASES:
        t = DATA[name]
        start = 1 if name != "moved" else 2
        columns = [
            [
                (1 if j >= start else -1) * (estimate(a) - estimate(b)) / 16
                for j, (a, b) in enumerate(
                    zip(pair["plus"], pair["minus"], strict=True)
                )
            ]
            for pair in t["training"]
        ]
        for r in range(3):
            for s in range(3):
                exact = iv.mpf(int(r == s))
                if name == "short_control" and r == s == 2:
                    exact += iv.mpf(".25")
                if name == "mixing_control":
                    exact += Q[r][1] * Q[s][1] / 4
                read = (
                    108
                    * gain
                    * sum(
                        Q[r][i] * columns[j][i] * Q[s][j]
                        for i in range(3)
                        for j in range(3)
                    )
                )
                assert abs(read - exact) < 0.005, read
                assert abs(108 * iv.mpf(t["modes"][r][s]) - exact) < 1e-12
