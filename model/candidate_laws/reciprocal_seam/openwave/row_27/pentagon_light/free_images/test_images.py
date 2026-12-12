"""Counter-only checks and analytic controls for the two optical apertures."""

from cmath import phase, rect
from hashlib import sha256
import json
from math import asin, degrees, pi, sqrt
from pathlib import Path
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.free_images import (
    reader,
    odd,
)

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "readings.json").read_bytes())


def test_two_developments_and_clock():
    assert DATA["design"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    r = DATA["r"]
    axis = rect(1, pi / 3)
    for case in DATA["cases"]:
        b = case["b"]
        source = r - b + axis * b
        a = -r + b * axis
        z = -b + (b - r) * axis
        assert abs(a - z / axis) < 1e-12
        short, long = sorted([abs(source - a), abs(source - z)])
        assert long < 2 * abs(source)
        assert abs(degrees(phase((source - a) * axis / (source - z))) - 30) < 1e-10
        clock = case["clock"]["moved_and_quarter_turned"]
        readings, error = reader.hands.read_hand(clock, 132)
        elapsed = readings[-1] - readings[0]
        assert abs(elapsed - case["gap"]) < 2 * error
        assert abs(elapsed - (long - short) * sqrt(6)) + 2 * error < 2
        assert (
            abs(
                case["plus_minus_delay"] - sqrt(6) * (abs(source - a) - abs(source - z))
            )
            < 1e-11
        )
        assert np.sign(case["turn"]) == np.sign(case["plus_minus_delay"])
        assert abs(abs(case["turn"]) - 30) < 2


def check_aperture(data, receipt, eps):
    z = reader.smooth(data)
    y = z[:, 0]
    k = receipt["at"] - 1
    # Every earlier sample cannot be a qualifying local maximum.
    margins = np.maximum(
        reader.CUT - y[1:k], (np.maximum(y[: k - 1], y[2 : k + 1]) - y[1:k]) / 2
    )
    assert margins.min() > eps
    assert y[k] > reader.CUT + eps and y[k] - max(y[k - 1], y[k + 1]) > 2 * eps
    rows = np.arange(k - 6, k + 4)
    dy = (y[rows + 1] - y[rows - 1]) / 2
    tube = z[rows, 1:] - y[rows, None]
    # Under per-entry errors, dz changes by eps and differences by 2 eps.
    limit = eps * (abs(tube).sum() + 12 * abs(dy).sum() + 120 * eps)
    assert degrees(asin(limit / receipt["modulus"])) < 0.002


def test_raw_ports_and_negative_controls():
    with np.load(HERE / "ports.npz") as archive:
        for c in DATA["cases"]:
            pulse, x, y = archive[str(c["b"])]
            assert pulse.shape == (720, 7)
            f = [x, y]
            r = reader.read(pulse, f)
            assert r["first"]["at"] == c["first"]["at"]
            assert r["second"]["at"] == c["second"]["at"]
            assert abs(r["turn"] - c["turn"]) < 1e-7
            arm = c["arm"]
            check_aperture(pulse, c["first"], 5.2e-11)
            check_aperture(pulse - f[arm], c["second"], 1.02e-10)
            for single in f:
                assert reader.read(single, f)["second"] is None
                assert odd.infer(single) is None
            # No subtraction. Compare the transverse channel with the
            # unused ordinary image. The other ordinary control is silent.
            vec = reader.ANGLE * np.exp(1j * arm * pi / 6)

            def transverse(p):
                return reader.smooth(p)[:, 1:] @ vec.imag / 3

            k = c["second"]["at"]
            win = slice(k - 10, k + 5)
            assert np.max(abs(transverse(f[arm]))) < 1e-15
            assert abs(transverse(pulse)[win]).max() > 3e-5
            assert (
                np.corrcoef(transverse(pulse)[win], transverse(f[1 - arm])[win])[0, 1]
                > 0.999
            )
            # A single symmetrical pulse and a delayed duplicate are still symmetrical.
            assert odd.infer(f[arm] + np.pad(f[arm][:-31], ((31, 0), (0, 0)))) is None


def test_held_odd_banks():
    result = json.loads((HERE / "odd.json").read_bytes())
    assert result["design_sha256"] == sha256((HERE / "ODD.md").read_bytes()).hexdigest()
    assert (
        result["source_sha256"]
        == sha256((HERE / "readings.json").read_bytes()).hexdigest()
    )
    with np.load(HERE / "odd.npz") as archive:
        for b, sign in (("30", 1), ("60", -1)):
            pulse, left, right = archive[b]
            # This detector has access only to the seven channels of one bank.
            r = odd.infer(pulse)
            assert abs(r["turn"] - 30 * sign) < 3
            assert abs(r["turn"] - result["cases"][b][0]["turn"]) < 1e-7
            assert odd.infer(left) is odd.infer(right) is None
            reflected = pulse[:, [0, 3, 2, 1, 6, 5, 4]]
            assert abs(odd.infer(reflected)["turn"] + r["turn"]) < 1e-8
