"""Two exact vacuum models with different Λ and the same measured clock boxes."""

from hashlib import sha256
import json
from pathlib import Path

from mpmath import iv
import numpy as np


def compare():
    raw = (
        Path(__file__).resolve().parents[1] / "comoving_echo/results.json"
    ).read_bytes()
    assert sha256(raw).hexdigest() == (
        "657dda9a378dc350ea17123a28323dc144eb6e47ff68b8bba32cce6d9fad0cd6"
    )
    data = json.loads(raw)
    assert data["release"] == "20261203-electric-seams-v1"
    run = data["runs"]["level202-r3000"]
    (peer,) = [p for p in run["routes"] if p["slot"] == 0]
    n = data["clock_trials_per_quadrature"]
    assert n == 8388608
    # Replay the actual preparation to separate finite count noise from
    # the clock program. This is a check of exposures only.
    source = Path(__file__).resolve().parents[3] / "cosmology/beacon-clock-audit.json"
    assert sha256(source.read_bytes()).hexdigest() == run["clock_receipt_sha256"]
    rng = np.random.default_rng(run["clock_seed"])
    for duty, panel in enumerate(run["hand_clicks"], 1):
        exposure = duty * np.arange(len(panel))
        angle = ((5 - np.sqrt(5)) / 2) * (np.pi / 6) * exposure
        p = 1 / 6 + np.stack([np.cos(angle), np.sin(angle)], axis=-1) / (4 * np.sqrt(3))
        np.testing.assert_array_equal(panel, rng.binomial(n, p))
        for link in run["routes"]:
            intervals = link["challenges"]
            assert len(intervals) == 7
            assert all(b < f for (_, _, b), (f, _, _) in zip(intervals, intervals[1:]))
            assert all(exposure[b] - exposure[a] == 2 * duty for a, _, b in intervals)
    phase = []
    for c, s in run["hand_clicks"][1]:
        x = iv.atan2(6 * s - n, 6 * c - n)
        if phase:
            while x.b < phase[-1].a:
                x += 2 * iv.pi
            assert 0.02 < (x - phase[-1]).a and (x - phase[-1]).b < 3.12
        phase.append(x)
    h, base = iv.mpf("0.004"), iv.mpf("0.7235")
    theta = h * base
    pad = iv.mpf("0.005677") / 2
    stamps = []
    for a, _, b in peer["challenges"]:
        stamps.extend((a, b))
        mid = (phase[b] + phase[a]) / 4
        measured = (phase[b] - phase[a]) / 4
        y = h * (mid - 26)
        z = iv.tan(theta) * (iv.exp(y) + iv.exp(-y)) / 2
        width = iv.ln(z + iv.sqrt(1 + z**2)) / h
        # Separate exact histories, each preserving every measured midpoint.
        assert abs(base - measured).b < iv.mpf("0.00069").a < pad.a
        assert abs(width - measured).b < iv.mpf("0.00168").a < pad.a
        assert width.a > base.b
        if a == 9:
            assert (width - base).a > iv.mpf("0.002").b
        print(a, *[round(float(v.mid), 8) for v in (mid, measured, base, width)])
    assert len(set(stamps)) == len(stamps) == 14
    print(run["receiver"], peer["beacon"], run["manifest_sha256"], sep="\n")


if __name__ == "__main__":
    iv.dps = 40
    compare()
