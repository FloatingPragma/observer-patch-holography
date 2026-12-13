"""Use both quadratures and the repeat to bound the missing whole turns."""

from hashlib import sha256
import json
from math import isqrt

from . import test_packet_width as port

# All bounds in millionths. Use directed integer arithmetic.
S = 10**6
PI = 3141593
ALPHA = 1820000
REFERENCE = 3474000


def upper_root(a, b):
    return isqrt(a * b) + 1


def test_reference_and_trace():
    totals = json.loads((port.HERE / "residual.json").read_bytes())
    fragments = json.loads((port.HERE / "fragment_flow.json").read_bytes())
    clock = json.loads((port.HERE / "clock_alias.json").read_bytes())
    assert totals["manifest_sha256"] == fragments["manifest"] == clock["manifest"]
    for k in ("holders", "layers", "priorities"):
        assert clock[k] == totals[k]
    uniform = next(x for x in totals["sectors"] if x["k"] == 1)
    assert uniform["dimension"] == 69300
    assert abs(complex(uniform["normalized_u_re"], uniform["normalized_u_im"])) < 0.0171
    even = next(
        x for x in fragments["sections"] if x["neutral"] == x["reflection"] == 1
    )
    assert 2 * even["minimum"] + 1e-5 < REFERENCE / S
    assert fragments["nonzero_middle"]["wait"] == 0
    assert fragments["nonzero_middle"]["joined"] > 0.33160
    # μ + π/2 − .018 sqrt(1 + (π/2)^2)
    mu = (52 * S) // 27 + (31 * (PI - 1)) // 12
    assert (2 * 1863000) ** 2 > 4 * S**2 + PI**2
    b = mu + (PI - 1) // 2 - 18 * 1863
    assert b > 11578000
    assert b - 2 * PI > 5295000 > ALPHA + PI
    assert b - REFERENCE > 8104000


def test_turns():
    raw = (port.PREV / "whole_release.json").read_bytes()
    clock = json.loads((port.HERE / "clock_alias.json").read_bytes())
    paired = json.loads((port.PREV / "double_port.json").read_bytes())
    assert paired["source_sha256"] == sha256(raw).hexdigest()
    assert clock["angle"] == paired["phase"] == ALPHA / S
    for k in ("holders", "layers", "priorities", "manifest", "unit"):
        assert paired[k] == clock[k]
    assert clock["unit"] == port.UNIT == 1000 * S
    for name, key, x, y, imag, floor, weight in [
        ("fourth", "fourth", 19300, 801, 620300, 1567000, 696000),
        ("control", "high", 17600, 1600, 518300, 1766000, 728000),
    ]:
        c = clock[name]
        unit = port.D // S
        for limit, matrix in [
            (x, port.D * port.ID - port.effect(c["real"])),
            (y, port.effect(paired[key])),
            (imag, port.effect(c["imag"])),
        ]:
            # +/- 1 ppm per binary rate, <=16 ppm per matrix.
            assert port.positive((limit - 16) * unit * port.ID - matrix)
        # E |wrapped phase minus sine| ≤ π sqrt(x y).
        err = (PI * upper_root(x, y)) // S + 1
        assert ALPHA + S - 2 * imag - err > floor
        assert (REFERENCE - floor) * S < 2 * (PI - 1) * (S - weight)
    c6 = clock["fourth"]
    p, q = [c6[k][5] for k in ("real", "imag")]
    y = paired["fourth"][5]
    x_hi, y_hi = (port.UNIT - p) // 1000 + 2, y // 1000 + 2
    middle = ALPHA + S - (2 * q) // 1000
    err = PI * upper_root(x_hi, y_hi) // S + 4
    assert middle - err > 2060500 and middle + err < 2083000
    assert (REFERENCE - 2060500) * S < 2 * (PI - 1) * (S - 775000)
