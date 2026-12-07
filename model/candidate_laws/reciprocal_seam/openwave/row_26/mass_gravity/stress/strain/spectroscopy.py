"""Read a neutral dimer's transfer and detuning from a three-basis Ramsey comparison."""

import argparse
from fractions import Fraction as Q
from itertools import product
import json
from math import asin, atan2, ceil, floor, hypot, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from .....row_03.local_clock_fringe.attachments import GAIN, GAPS, hand_chip
from .. import park
from ..balance import INPUT, JOINT_SHA, TRANSFER_SHA, pinned, reservoir, st

HERE = Path(__file__).resolve().parent
PARK_SHA = "d4467139c9c6d3588b752655f2d06f742339b2758b38a9c8bfba8256326d24be"
SETTINGS = {"intact": (), "left": (0,), "right": (1,), "symmetric": (0, 1)}
SHOTS, SEED = 2**24, 26073502
# Fourteen binary probabilities per bank (eight hand readings, three start and three end stock
# quadratures), four settings and three panels. Simultaneous across the receipt.
EPS = sqrt(log(2 * 14 * 4 * 3 / 0.01) / (2 * SHOTS))


def blocks(at, panel, info):
    left, right = panel["controls"]["dimer"]
    guard = panel["guard"]
    assert right == panel["reservoir"]
    parked = set(map(tuple, panel["controls"]["parked_bonds"]))
    waves = [
        reservoir.opening(
            st.booking(info["roles"]),
            info["charge_matched_reference"]["positive_charge_owners"],
            at,
            signs,
            right,
        )
        for signs in product((0, 1), repeat=2)
    ]
    keys = set().union(*(w.keys() for w in waves))
    withdrawing = []
    for u in (left, right):
        spectator = min(
            v
            for v in at(u)
            if v not in {left, right, guard, *at(guard)}
            and all(dict(k[0]).get(v, 4) == 4 for k in keys)
        )
        e = reservoir.edge(u, spectator)
        assert e in parked and u in at(spectator)
        withdrawing.append(e)
    settings = {}
    for name, removed in SETTINGS.items():
        sector = set()
        for key in keys:
            ((other, _),) = reservoir.update(key, left, right, reservoir.exchange)
            pair = [other, key]  # vacancy at left / at right
            bonds = park.occupied_bonds(pair, at) - {withdrawing[i] for i in removed}
            columns = [park.generator({k: Q(1)}, bonds, parked) for k in pair]
            assert all(col.keys() <= set(pair) for col in columns)
            a, b = columns[0][other], columns[1][key]
            hop = columns[0][key]
            assert hop == columns[1][other] == Q(-1, 2)
            sector.add((a - b, -2 * hop))
        assert len(sector) == 1
        settings[name] = sector.pop()
    assert settings == {
        "intact": (0, 1),
        "left": (-8, 1),
        "right": (8, 1),
        "symmetric": (0, 1),
    }
    return withdrawing, settings


def bounds(lo, hi):
    return [floor(lo * 10**7) / 10**7, ceil(hi * 10**7) / 10**7]


def port_readings(chip, t):
    h, pairs = chip
    return np.array(
        [
            [abs((expm(-1j * v * h) @ pair)[0]) ** 2 for pair in pairs]
            for v in (0.19, 0.19 + t)
        ]
    )


def time_interval(counts):
    x, y = np.moveaxis(np.array(counts) / SHOTS - 1 / 6, 2, 0)
    phases = np.arctan2(y, x)
    step = phases[1] - phases[0]
    errors = 2 * asin(sqrt(2) * EPS / GAIN) / np.array(GAPS)
    assert np.all(step > errors * np.array(GAPS)) and np.all(
        step + errors * np.array(GAPS) < pi
    )
    centers = step / np.array(GAPS)
    lo, hi = max(centers - errors), min(centers + errors)
    assert lo < hi
    return (lo, hi)


X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
# Swap the original sharp right vacancy to the left and book a quarter exchange
# on the intact station. Start-of-dwell tomography independently checks this
# preparation and bounds its error before inferring a frequency.
PREPARED = expm(1j * pi * X / 4) @ np.array([1, 0])


def source_probabilities(delta, exchange, t):
    # A fresh positive-Y quadrature preparation is coherent in the two parity
    # levels. A sharp parity eigenstate at balance would give a static fringe.
    h = (float(delta) * Z - float(exchange) * X) / 2
    psi = expm(-1j * t * h) @ PREPARED
    return np.array([(1 + (psi.conj() @ op @ psi).real) / 2 for op in (X, Y, Z)])


def read(rng, chip, delta, exchange, t):
    return dict(
        start=rng.binomial(SHOTS, source_probabilities(0, 1, 0)).tolist(),
        port=rng.binomial(SHOTS, port_readings(chip, t)).tolist(),
        stock=rng.binomial(SHOTS, source_probabilities(delta, exchange, t)).tolist(),
    )


def decode(bank):
    tmin, tmax = time_interval(bank["port"])
    x, y, z = 2 * np.asarray(bank["stock"]) / SHOTS - 1
    sine = hypot(x, z)
    # Radius of the reconstructed three-component Bloch vector. The source
    # is pure on each tagged branch, so the true vector has length one.
    start = 2 * np.asarray(bank["start"]) / SHOTS - 1
    target = np.array([0, 1, 0])
    # Rotation preserves the initial distance from +Y. Carry that measured
    # distance to the terminal frame before reconstructing the axis and phase.
    prep_error = np.linalg.norm(abs(start - target) + 2 * EPS)
    radius = 2 * sqrt(3) * EPS + prep_error
    phase = atan2(sine, y)
    dphase = asin(radius)
    assert dphase < phase < pi - dphase and 10 * tmax < pi
    omega = ((phase - dphase) / tmax, (phase + dphase) / tmin)
    tau = 2 * EPS + prep_error
    sine_lo, sine_hi = sine - sqrt(2) * tau, sine + sqrt(2) * tau
    assert sine_lo > 0

    def axis_interval(component):
        return bounds(
            min(
                q * f / s
                for q in (-component - tau, -component + tau)
                for f in omega
                for s in (sine_lo, sine_hi)
            ),
            max(
                q * f / s
                for q in (-component - tau, -component + tau)
                for f in omega
                for s in (sine_lo, sine_hi)
            ),
        )

    return dict(
        local_duration=bounds(tmin, tmax),
        frequency=bounds(*omega),
        exchange=axis_interval(z),
        detuning=axis_interval(x),
    )


def run(archive):
    held = pinned(HERE.parent / "park.json", PARK_SHA)
    tr = pinned(INPUT / "sphere-transfer.json", TRANSFER_SHA)
    old = pinned(INPUT / "joint-exterior.json", JOINT_SHA)
    rng = np.random.default_rng(SEED)
    chip = hand_chip()
    assert np.allclose(source_probabilities(0, 1, 0), [0.5, 1, 0.5])
    assert np.allclose(source_probabilities(0, 0, 0.30), [0.5, 1, 0.5])
    for sign in (-1, 1):
        sharp_parity = np.array([1, sign]) / sqrt(2)
        evolved = expm(1j * 0.30 * X / 2) @ sharp_parity
        assert np.isclose(abs(np.vdot(sharp_parity, evolved)) ** 2, 1)
    assert np.allclose(
        source_probabilities(0, 0.5, 0.3), source_probabilities(0, 1, 0.15)
    )
    assert not np.allclose(port_readings(chip, 0.3), port_readings(chip, 0.15))
    panels = {}
    for name in ("level2", "level202-r3000", "level202-r7904"):
        if name == "level2":
            _, row = st.small_rows(archive, name)
            info = next(
                s for s in tr["small_spheres"][name]["sources"] if s["roles"][2] == 304
            )
            panel = held["panels"][name]
        else:
            row = st.mounted_rows(archive, int(name.split("-r")[1]))
            info = tr["level202"]
            panel = held["panels"]["level202-r3000"]
        gates, settings = blocks(st.services(row), panel, info)
        by_setting = {}
        for arm, (d, j) in settings.items():
            bank = read(rng, chip, d, j, 0.30)
            recovered = decode(bank)
            for quantity, value in (
                ("frequency", hypot(float(j), float(d))),
                ("exchange", j),
                ("detuning", d),
            ):
                lo, hi = recovered[quantity]
                assert lo <= value <= hi
            by_setting[arm] = dict(counts=bank, intervals=recovered)
        panels[name] = dict(
            dimer=panel["controls"]["dimer"],
            clock_owner=panel["reservoir"],
            withdrawn_contacts=[list(edge) for edge in gates],
            settings=by_setting,
        )
    return dict(
        release=old["release"],
        manifests=old["manifests"],
        parent_park_sha256=PARK_SHA,
        shots_per_binary_bank=SHOTS,
        seed=SEED,
        simultaneous_coverage=0.99,
        source_frequency_band=[0, 10],
        panels=panels,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=st.DEFAULT)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = run(args.archive)
    output = HERE / "spectroscopy.json"
    if args.write:
        output.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(output.read_text()):
        raise SystemExit("Different dimer spectroscopy records.")
    print(
        "Verified local Ramsey spectroscopy against both port hands on all three panels."
    )
