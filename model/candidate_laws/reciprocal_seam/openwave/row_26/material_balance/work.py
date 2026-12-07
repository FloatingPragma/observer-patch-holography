"""Use a conditional phase reading to calibrate the work of a clamped contact switch."""

import argparse
from hashlib import sha256
import json
import math

import numpy as np
from scipy.linalg import expm

from . import measure as base

OUT = base.HERE / "work.json"
MEAN_SHA = "45fa6a00eea663829c3847b9794d822e0b82808bd8ec8774e421d174b46fca60"
N = 2**38
# Per panel: four clock quadratures, four guide-phase banks, four energy banks.
EPS = math.sqrt(math.log(2 * 36 / 0.005) / (2 * N))
# Six previously acquired intact-contact probability banks enter the forecast.
OLD_EPS = math.sqrt(math.log(2 * 6 / 0.005) / (2 * base.SHOTS))
DT = 1 / 32
GAP = (5 + math.sqrt(5)) / 2
SWING = 1 / (4 * math.sqrt(3))


def interval(lo, hi):
    return [math.floor(lo * 1e7) / 1e7, math.ceil(hi * 1e7) / 1e7]


def product(a, b):
    points = [x * y for x in a for y in b]
    return min(points), max(points)


def subtract(a, b):
    return a[0] - b[1], a[1] - b[0]


def gains(archive, rng):
    # Established zero-port mode pair in native generator-exposure units.
    clock = []
    phase = []
    for t in (0.19, 0.19 + DT):
        p = 1 / 6 + SWING * np.array([math.cos(GAP * t), math.sin(GAP * t)])
        c = rng.binomial(N, p)
        clock.append(c.tolist())
        x, y = c / N - 1 / 6
        phase.append(math.atan2(y, x))
    d = (phase[1] - phase[0]) / GAP
    e = 2 * math.asin(math.sqrt(2) * EPS / SWING) / GAP
    time = [d - e, d + e]
    assert 0 < time[0] <= DT <= time[1] < 0.04
    raw, readings = {}, {}
    for setting, intact in (("on", True), ("off", False)):
        H, _, _ = base.generator_split(archive, intact)
        counts, deltas = [], []
        for k in (0, 2):
            # Clamp swaps throughout the phase comparison. Removing their
            # equal offset from all stocks has no effect on these differences.
            detuning = H[k, k] - H[k + 1, k + 1]
            assert abs(detuning) * 0.04 < math.pi / 2
            hit = int(rng.binomial(N, (1 + math.sin(DT * detuning)) / 2))
            y = 2 * hit / N - 1
            angles = [math.asin(y - 2 * EPS), math.asin(y + 2 * EPS)]
            deltas.append(product(angles, [1 / time[1], 1 / time[0]]))
            counts.append(hit)
        raw[setting] = counts
        contrast = subtract(deltas[1], deltas[0])
        readings[setting] = [v / 2 for v in contrast]
        assert readings[setting][0] <= (8 if intact else 0) <= readings[setting][1]
    return dict(
        clock_counts=clock,
        exposure_interval=interval(*time),
        guide_phase_counts=raw,
        measured_load_on=interval(*readings["on"]),
        measured_load_off=interval(*readings["off"]),
        on_minus_off=interval(*subtract(readings["on"], readings["off"])),
    )


def held_work(row, prior, calibration, rng):
    H, ds, dg = base.generator_split(row["apparatus"], True)
    U = expm(-0.5j * H)
    maximum = abs(ds) + abs(dg) + 2 + 8
    weights = np.array([abs(ds), 1, abs(dg), 1, 8]) / maximum
    counts, means = {}, {}
    for name, sign in (("upper", -1), ("lower", 1)):
        psi = U @ (np.array([0, 1, 0, sign]) / math.sqrt(2))
        probs = [float((psi.conj() @ obs @ psi).real) for obs in base.BANKS.values()]
        counts[name], means[name] = {}, {}
        for setting, g in (("on", 1), ("off", 0)):
            # One randomly chosen registered local binary analyzer per copy.
            # Multiplying its yes probability by maximum yields mean material
            # energy up to the same additive constant for both configurations.
            chances = [
                probs[0] if ds >= 0 else 1 - probs[0],
                1 - probs[1],
                probs[2] if dg >= 0 else 1 - probs[2],
                1 - probs[3],
                g * probs[4],
            ]
            bookings = rng.multinomial(N, weights)
            yes = rng.binomial(bookings, np.clip(chances, 0, 1))
            counts[name][setting] = dict(
                analyzer_bookings=bookings.tolist(), yes=yes.tolist()
            )
            means[name][setting] = maximum * yes.sum() / N
            c = np.diag([0, 8, 8, 0])
            exact = (psi.conj() @ (H - (1 - g) * c) @ psi).real
            const = abs(min(ds, 0)) + abs(min(dg, 0)) + 1 - H[3, 3]
            assert abs(means[name][setting] - exact - const) <= maximum * EPS

    # On minus off is the energy released by withdrawal, at identical frozen
    # populations and coherences. No time is spent evolving under the new gain.
    observed = sum(
        w * (means[k]["on"] - means[k]["off"]) for k, w in (("upper", 1), ("lower", -1))
    )
    precision = 4 * maximum * EPS
    whole = interval(observed - precision, observed + precision)
    old = prior["settings"]["intact"]["counts"]
    dp = (
        old["upper"]["different_contact_stocks"]
        - old["lower"]["different_contact_stocks"]
    ) / base.SHOTS
    target = interval(
        *product([dp - 2 * OLD_EPS, dp + 2 * OLD_EPS], calibration["on_minus_off"])
    )
    assert max(whole[0], target[0]) <= min(whole[1], target[1])
    assert whole[0] > 0 if dp > 0 else whole[1] < 0
    # If a future physical ruler establishes a 10% contraction, a contact
    # proportional to length loses exactly 0.1 times its initial clamped energy.
    small = interval(*product([0.1, 0.1], target))
    assert min(abs(a) for a in small) > 2 * precision
    return dict(
        random_analyzer_weights=weights.tolist(),
        energy_counts=counts,
        predicted_released_work_difference=target,
        read_released_work_difference=whole,
        calibrated_difference_halfwidth=precision,
        proposed_ten_percent_compression_responsive_release=small,
    )


def run():
    raw = base.MATERIAL.read_bytes()
    recorded = base.OUT.read_bytes()
    assert (
        sha256(raw).hexdigest() == base.MATERIAL_SHA
        and sha256(recorded).hexdigest() == MEAN_SHA
    )
    material, prior = json.loads(raw), json.loads(recorded)
    rng = np.random.default_rng(26074400)
    panels = {}
    for name, row in material["panels"].items():
        cal = gains(row["apparatus"], rng)
        panels[name] = dict(
            phase_calibration=cal,
            clamped_work=held_work(row, prior["panels"][name], cal, rng),
        )
    return dict(
        manifests_sha256=material["manifests"],
        generator_sha256=base.MATERIAL_SHA,
        archived_material_balance_sha256=MEAN_SHA,
        seed=26074400,
        shots_per_new_bank=N,
        joint_confidence=0.99,
        panels=panels,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    text = json.dumps(run(), indent=2) + "\n"
    if args.write:
        OUT.write_text(text)
    elif text != OUT.read_text():
        raise SystemExit("Contact work control changed")
    print(
        "Verified native switch calibration, held clamped work and conditional strain sensitivity on three apertures."
    )
