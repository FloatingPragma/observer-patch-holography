"""Can observers locate the released weak pair using only final meter records?"""

from hashlib import sha256
from itertools import combinations
import json

import numpy as np

from . import free_meter as meter


def opposite_on_every_release(readings, addresses):
    left, right = addresses
    return bool(np.all(readings[left] * readings[right] == -1))


def locate(axes):
    # Search all station pairs on X. Keep the list fixed for the Y and Z reads.
    count = len(axes[0])
    discovery = [pair for pair in combinations(range(count), 2)
                 if opposite_on_every_release(axes[0], pair)]
    confirmed = [pair for pair in discovery
                 if all(opposite_on_every_release(axis, pair) for axis in axes[1:])]
    return discovery, confirmed


def run():
    level = 2  # Smallest archived whole sphere with two later contacts per endpoint.
    manifest = json.loads((meter.RUNS / "manifest.json").read_text())
    spec = next(r for r in manifest["runs"] if r["level"] == level)
    registered = json.loads((meter.HERE / "free-meter.json").read_text())
    receipt = next(r for r in registered["runs"] if r["level"] == level)
    loads, births, _ = meter.release(meter.RUNS, spec)
    singlet = meter.channels()[0, 2]
    tensor = singlet.reshape((meter.SIZE,) * 4)
    product = np.kron(np.trace(tensor, axis1=1, axis2=3),
                      np.trace(tensor, axis1=0, axis2=2))

    rng = np.random.default_rng(np.random.SeedSequence([meter.SEED, level]))
    source_axes, control_axes = [], []
    for axis, analyzer in zip("XYZ", meter.effects(), strict=True):
        for state, readings, digest_key in (
            (singlet, source_axes, "all_station_readings_sha256"),
            (product, control_axes, "uncorrelated_control_sha256"),
        ):
            panel = meter.measure(loads, births, state, analyzer, rng)
            meter.check(sha256(panel.tobytes()).hexdigest() == receipt["settings"][axis][digest_key],
                        "Meter readings differ from the registered panel")
            readings.append(panel)

    discovery, found = locate(source_axes)
    control_discovery, control_found = locate(control_axes)
    # Unblind the archived formation and subsequent service receipts only for scoring.
    actual = {(int(a), int(b)) for a, b, _, _ in births}
    four_contacts = {(int(a), int(b)) for a, b, first, second in births
                     if first == second == 2}
    identified = set(found)
    return {
        "level": level, "observers": len(loads),
        "unordered_pairs_searched": len(loads) * (len(loads) - 1) // 2,
        "independent_preparations_per_axis": meter.REPEATS,
        "discovered_on_X": len(discovery), "confirmed_on_Y_and_Z": found,
        "formed_pairs": len(actual), "identified_formed_pairs": len(identified & actual),
        "missed_formed_pairs": len(actual - identified),
        "false_identifications": len(identified - actual),
        "formed_pairs_with_four_later_contacts": len(four_contacts),
        "identified_after_four_later_contacts": len(identified & four_contacts),
        "product_control_X": len(control_discovery),
        "product_control_confirmed": len(control_found),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
