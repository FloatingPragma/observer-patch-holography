"""Conditional e, mu, tau phase-gap bounds from station 2603's two paid quadratures."""

import cmath
from fractions import Fraction as F
import gzip
import json
from math import ceil, floor
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE / "read.py"))
source = runpy.run_path(str(HERE.parents[1] / "flags/aliases.py"))
GAIN = reader["GAIN"]


def atan_bounds(q):
    """Alternating series for atan(1/q); an even number of terms underestimates."""
    n = 24
    low = sum(F((-1) ** k, (2 * k + 1) * q ** (2 * k + 1)) for k in range(n))
    return low, low + F(1, (2 * n + 1) * q ** (2 * n + 1))


def winding_boxes(max_gap, beta, ratio, turn):
    """Necessary windows for x and r*x to lie beta-close to integer turns."""
    rl, rh = ratio
    tl, th = turn
    result = {}
    for n in range(floor((max_gap + beta) / tl) + 1):
        lo, hi = max(0, n * tl - beta), min(max_gap, n * th + beta)
        start = max(0, ceil((rl * lo - beta) / th))
        stop = floor((rh * hi + beta) / tl)
        for m in range(start, stop + 1):
            left, right = max(lo, (m * tl - beta) / rh), min(hi, (m * th + beta) / rl)
            if left <= right:
                result[n, m] = (left, right)
    return result


def detector_setting(electron, muon, mass_error, turn):
    # SI h and eV are exact. Convert h to MeV seconds using the shared clock standard.
    units = runpy.run_path(str(HERE.parents[2] / "joint/scale.py"))
    h = F(str(units["H"])) / (10**6 * F(str(units["EV"])))
    gap = muon - electron
    half_cycle = h / (2 * gap)
    # At most 1% dwell error and the full rectangular mass error. At a phase
    # separation of pi + delta, the two unit vectors sum to length <= |delta|.
    phase_error = turn[1] / 2 * (F(1, 100) + F(101, 100) * mass_error / gap)
    amplitude_limit = 1 - F(1, 100) * (2 - phase_error)
    assert F("1.96660e-23") < half_cycle < F("1.96661e-23")
    assert amplitude_limit < F("0.980315")
    planck_phase = turn[1] * gap * F(str(units["PLANCK_TIME"])) / h
    assert F("8.612e-21") < planck_phase < F("8.613e-21")
    print(
        f"Electron–muon half cycle: {float(half_cycle):.6g} s; "
        f"amplitude <= {float(amplitude_limit):.7f} with 1% clock error."
    )
    print(
        f"If one dwell lasts one Planck time: {float(planck_phase):.6g} rad for the gap."
    )


def run():
    with gzip.open(reader["ENERGY"] / "flight/quadratures.json.gz", "rt") as stream:
        pages = json.load(stream)["readerPages"]
    weight = F(1, 100)
    angles = {4: F("0.00644741"), 5: F("0.00507446")}
    for t, setup in ((4, "short/locked4"), (5, "short/local5")):
        codes = [reader["remote"](pages[setup][f]) for f in ("cosine", "sine")]
        norm_squared = sum(
            reader["minimum_square"](reader["coordinate"](c)) for c in codes
        )
        angle = angles[t]
        # A pair chord squared is at most (4/w)(1-|A|). The Taylor lower
        # bound for 2 sin(angle/2) certifies a strict angular enclosure.
        lower_chord = angle - angle**3 / 24
        assert norm_squared > (1 - weight * lower_chord**2 / 4) ** 2
    a5, b5 = atan_bounds(5)
    a239, b239 = atan_bounds(239)
    # Machin's identity. These turn bounds are rational and outward.
    turn = (32 * a5 - 8 * b239, 32 * b5 - 8 * a239)
    assert 5 * angles[4] + 4 * angles[5] < turn[0]
    beta = min(angle / t for t, angle in angles.items())

    e, mu, tau = source["masses"]
    de, dmu, dtau = source["errors"]
    detector_setting(e, mu, de + dmu, turn)
    # (tau-e)/(mu-e) increases with tau and e, and decreases with mu.
    rl = (tau - dtau - (e - de)) / (mu + dmu - (e - de))
    rh = (tau + dtau - (e + de)) / (mu - dmu - (e + de))
    assert F("16.8937069") < rl < rh < F("16.8954196")
    boxes = winding_boxes(2048 / rl, beta, (rl, rh), turn)
    assert set(boxes) == {(0, 0), (19, 321)}
    assert boxes[0, 0][1] < F("0.00006008")
    assert F("119.37950") < boxes[19, 321][0] < boxes[19, 321][1] < F("119.38154")
    assert set(winding_boxes(F("119.37950"), beta, (rl, rh), turn)) == {(0, 0)}
    assert set(winding_boxes(1792 / rl, beta, (rl, rh), turn)) == {(0, 0)}

    tau_alias = e + F(321, 19) * (mu - e)
    assert abs(tau_alias - tau) <= dtau
    original = json.loads((HERE / "books.json").read_text())["ground"]
    tau_turns = (-160, -141, 161)
    assert all(-1024 < original + float(k * turn[0]) < 1024 for k in tau_turns)
    # The aliases give identical amplitudes algebraically. Check the actual
    # codes too, and a small strictly positive scale at central mass values.
    for energies in (
        [original + float(k * turn[0]) for k in tau_turns],
        [original + 1e-8 * float((m - e) / (mu - e)) for m in (e, mu, tau)],
    ):
        for t, key in ((4, "short/locked4"), (5, "short/local5")):
            # Give the three families positive weights 1/3 each. Remove
            # the mean small offset using the free common energy zero.
            offset = (
                0 if energies[1] - energies[0] > 1 else sum(energies) / 3 - original
            )
            z = sum(cmath.exp(1j * t * (v - offset)) for v in energies) / 3
            assert [round(GAIN * z.real), round(GAIN * z.imag)] == [
                reader["remote"](pages[key][f]) for f in ("cosine", "sine")
            ]
    print("Pair phase within", float(beta), "rad of a full turn.")
    print(
        "Under the point-energy band, winding pairs and outer ranges:",
        {pair: tuple(map(float, interval)) for pair, interval in boxes.items()},
    )
    print("Equal-shape sectors under the full chamber norm bound allow only (0,0).")
    print("Large point-band witness uses tau mass", float(tau_alias), "MeV.")


if __name__ == "__main__":
    run()
