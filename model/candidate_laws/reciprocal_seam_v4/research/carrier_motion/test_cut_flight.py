"""Independent checks on the unaveraged tag and round-trip times."""

import json

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import cut_flight as f

RAW = json.loads(f.PATH.read_bytes())
DATA = json.loads((f.HERE / "cut_flight.json").read_bytes())


def test_exchange_on_real_sector():
    # All proposed appointment times for a fixed readout. Match the
    # original swaps and apply the two phase signs before continuing.
    size = 40
    edges = [(i, i + 1) for off in range(2) for i in range(off, size - 1, 2)]
    s = Sector(edges, dict.fromkeys(range(size), 1) | {16: 2}, [0] * (size - 1))
    mark = np.array([w.index(2) for w in s.words])
    e = np.isin(mark, (16, 17)) / np.sqrt(2)
    a, b = (expm(-1j * s._generator(g)) for g in s.layers)
    gate = b @ a
    tag = edges.index((20, 21))
    sign = 1 - 2 * np.isin(mark, (20, 21))
    record = f.trace(RAW["panels"]["A"], "B")
    for t in range(10):
        out = []
        for choice in range(t + 1):
            v = e
            for k in range(t + 1):
                if choice == k:
                    v = sign * v[s.swaps[tag]]
                if k < t:
                    v = gate @ v
            out.append(e @ v)
        ref = e @ np.linalg.matrix_power(gate, t) @ e
        assert abs((ref - np.mean(out)) * (t + 1) / 2 - record[t]) < 1e-12
    assert abs(record[:4]).max() < 1e-12
    assert abs(record[4]) > 0.01


def test_spatial_resolvent():
    # Independent of the clock. Compare every retag response at a
    # damped frequency, without the release envelope.
    q = 0.95
    z = 1j * q
    r = -(1 + q * q - q - (1 - q) * np.sqrt(1 + q * q)) / q
    e = (1 - 1j) / 2 * (1 + z) / np.sqrt(1 - z * z)
    ids = RAW["first_taps"]
    for a, panel in RAW["panels"].items():
        for b in panel:
            if b == "idle":
                continue
            d = abs(ids[a] - ids[b]) // 2
            assert abs((z**f.N) @ f.trace(panel, b) - (e * r**d) ** 2) < 2e-11


def test_two_legs_and_clock():
    ab, ba = DATA["transmissions"].values()
    for x, y in zip(ab, ba, strict=True):
        assert abs(x + y - DATA["echoes"]["AB"]["sweeps"]) < 2e-7
    ids = DATA["first_taps"]
    for (a, b), r in DATA["echoes"].items():
        flight = np.sqrt(2) * abs(ids[a] - ids[b])
        assert abs(flight - r["sweeps"]) < 2e-7
        assert abs(flight - r["peak"]) < 0.51
        assert r["response_error"] < 0.000011
        assert abs(flight - r["no_carrier"]) > 300
    for x, y in DATA["line"]["two_discrepancies"].values():
        assert x < 6e-8 and y > 5
    assert abs(DATA["line"]["home_offset"]) < 1e-8


def test_two_distinct_timing_losses():
    t = DATA["timing"]
    for v in t["rows"]:
        total = v["direct_remote"] - v["ratio"] * t["remote_idle"]
        assert abs(total - v["shape_shift"] - v["remote_bias"]) < 1e-7
        assert abs(v["launch_marker"] - v["echo_marker"]) < 1e-5
    last = t["rows"][-1]
    assert last["outside_mass_share"] > 0.52
    assert last["remote_bias"] > 3.8 and last["shape_shift"] > 8.36
    # The reset chain on the transmitted marker is another question.
    reset = np.prod([r["echo_ratio"] for r in t["rows"][:7]])
    assert abs(reset - last["ratio"]) > 0.01


def test_replay():
    fresh = f.c.clean(f.make())
    assert fresh == DATA


def test_scalar_product_and_legs_are_different_observations():
    # Same tapes. The angular comparison multiplies E and D at each
    # lag. Transport of a carrier on each path asks a different question.
    data = json.loads(f.c.INPUT.read_bytes())["probabilities"]

    def reading(key):
        corr = f.c.read(data, key)[0]
        return f.mean(f.convolve(corr * f.CARRIER, f.ENVELOPE)) - 48

    local = reading("AA")
    assert abs(local - 0.4375548) < 1e-6
    for key in ("AB", "BA"):
        remote = reading(key)
        assert abs(remote - 3.3521047) < 1e-6
        assert min(abs(remote - local - t) for t in DATA["transmissions"][key]) > 0.086
