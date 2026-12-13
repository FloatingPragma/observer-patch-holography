"""Absolute attribution versus differences measured on complete neutral trials."""

from cmath import exp, phase
from hashlib import sha256
import json
from math import pi
from pathlib import Path

HERE = Path(__file__).parent
HELD = HERE / "nine_meter.json"
H = json.loads(HELD.read_bytes())
J = json.loads((HERE / "nine_balance.json").read_bytes())
M = json.loads((HERE.parent / "row_14/mobile_charge.json").read_bytes())
UNIT = 10**9


def price(rows, col=None):
    def total(v):
        return sum(v) if col is None else sum(x[col] for x in v)

    return (
        sum(total(r["square"]) / 108 + pi / 2 * total(r["odd"]) for r in rows[:4])
        / UNIT
    )


def test_stationary_attribution():
    assert J["nine_sha256"] == sha256(HELD.read_bytes()).hexdigest()
    for key in ("holders", "manifest", "path_sha256", "priorities", "layers", "unit"):
        assert H[key] == M[key] == J[key]
    assert H["unit"] == UNIT and M["external_P"] == round(UNIT / 3)
    assert M["companion"] == 1557806145 and H["holders"][-1] == 1557806862
    h = price(H["N"]["stops"]) - price(H["P"]["stops"])
    assert abs(h - 0.189704196) < 1e-8
    n = [price(M["N"], i) for i in range(2)]
    p = [price(M["P"], i) + 1 / 3 for i in range(2)]
    mobile = [x - y for x in n for y in p]
    assert abs(mobile[0] - h + 0.640944165) < 1e-8
    # Every stationary mixture lies in the convex hull of the four differences.
    assert min(mobile) - h - 0.0004 > -0.7223
    assert max(mobile) - h + 0.0004 < -0.5784
    for alpha in (0, 1):
        assert h + alpha / 3 - 0.0002 > 0.1895
        assert max(mobile) + alpha / 3 + 0.0002 < -0.0555
    assert min(mobile) + 1 / 3 + 0.20 - 0.0002 > 0.0009
    assert max(mobile) + 0.3889 + 0.0002 < 0
    assert min(mobile) + 0.5326 - 0.0002 > 0

    def joined(k):
        return 32 * (J[k][0] - J[k][1]) / UNIT

    assert joined("stationary") - 0.0014 > 0.0425
    assert max(joined("cut"), joined("swap")) + 0.0014 < 0
    assert min(H[c]["stops"][2]["changed_charge"] for c in ("N", "P")) > 0.42 * UNIT


def test_terminal_clock_and_missing_calibration():
    # Z is the common charge port reconstructed without a phase label on the trial.
    for key in ("ports", "shifted"):
        r = H[key]
        z = [(a - b + 1j * (d - c)) / (2 * UNIT) for a, b, c, d in r["terminal_L"]]
        q = (r["phase"][0] - r["phase"][1]) / UNIT
        assert abs(phase(z[1] / z[0]) - q) < 2e-7
        assert min(map(abs, z)) > 0.00729
        for n, value in zip(H["sweeps"], z, strict=True):
            # Assign -xi to the active P and +xi to its parked L.
            for xi in (-0.20, 0, 0.20):
                predicted = z[0] * exp(1j * n * (q + xi)) * exp(-1j * n * xi)
                assert abs(value - predicted) < 1e-8

    # Hypothetical extra exposure on the companion ONLY. Directly adding an
    # L phase is a sensitivity control, not a measurement of its price.
    a, b, c, d = H["ports"]["terminal_L"][0]
    z0 = (a - b + 1j * (d - c)) / (2 * UNIT)
    assert z0.imag == 0
    z1 = z0 * exp(-0.20j)
    assert (z0 - z1).imag > 0.00144
    assert abs(phase(z1 / z0) + 0.20) < 1e-12
    assert abs(z1 - z0 * exp(-1j * (0.20 + 2 * pi))) < 1e-14
