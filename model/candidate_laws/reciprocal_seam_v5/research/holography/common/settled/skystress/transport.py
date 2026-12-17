"""A sharp limit on moving an unknown sky cell using the same primary supply."""

import argparse
import json
from fractions import Fraction as F
from math import sqrt
from pathlib import Path

import numpy as np

from ..sky import sky


def pulses():
    # Watch the single neutral at H immediately after the Ch pulse. On H,
    # route it back through the same contact and onward to A. No read of r.
    u = sky.product((3,))
    u /= u[0, 0]  # Subtract the common H-J phase on the one-neutral sector.
    empty = sky.ROOT.copy()
    empty[4, 4] = 0
    click = sky.ROOT - empty
    route = (3, 3, 2, 2)
    return [empty @ u, sky.product(route) @ click @ u]


def active(launch, word):
    # Integrated phase-generator mean in units pi/4. Only zero flux links.
    v = launch.copy()
    total = 0.0
    for i in word:
        assert i in (2, 3)
        total += abs(v[i] - v[i + 1]) ** 2
        v = sky.pulses()[i] @ v
    return float(total)


def read(ks):
    # Two banks of terminal measurements, on copies.
    byside = []
    for inside in (True, False):
        rec = []
        for axis in sky.AXES:
            effects = [
                a - b for a, b in (sky.effects(inside, name) for name in sky.AXES)
            ]
            plusminus = []
            for sign in (1, -1):
                inp = sky.prepare(axis, sign)
                rails = [(op @ inp)[2:4] for op in ks]
                assert abs(sum(np.vdot(x, x) for x in rails) - 1) < 1e-12
                plusminus.append(
                    [sum(np.vdot(x, e @ x).real for x in rails) for e in effects]
                )
            rec.append(plusminus)
        data = np.array(rec)
        shift = data.mean(axis=1)
        assert abs(shift - shift[0]).max() < 1e-12
        M = ((data[:, 0, :] - data[:, 1, :]) / 2).T
        byside.append(np.column_stack((M, shift[0])))
    assert abs(byside[0] - byside[1]).max() < 1e-12
    return byside[0]


def tagged():
    # Native Z launch at the cell centre. Nearby ±X, ±Y, ±Z labels occur
    # only inside the untagged part, held fixed when the switch reverses.
    v = sky.ROOT[:, 3]
    swap = sky.product((2, 2))
    cal = []
    for inside in (False, True):
        P = [a - b for a, b in (sky.effects(inside, c) for c in sky.AXES)]

        def means(v, ops=P):
            w = v[2:4]
            return np.array([np.vdot(w, o @ w).real for o in ops])

        paths = {}
        for axis in sky.AXES:
            for sign in (-1, 1):
                # Conditional AC launch weights. Flag C with 2/32, keep
                # A with 27/32, C with 1/32 and the unknown pole with 2/32.
                keep = (
                    27 * means(sky.ROOT[:, 2])
                    + means(v)
                    + 2 * means(sky.prepare(axis, sign))
                ) / 32
                records = np.array(
                    [keep + means(x) / 16 for x in (v, swap @ v, swap @ swap @ v)]
                )
                ref = np.r_[0, 0, 0.75] + sign * np.eye(3)[sky.AXES.index(axis)] / 16
                assert (
                    abs(
                        records - ref - np.array([[0, 0, 0], [0, 0, 1 / 8], [0, 0, 0]])
                    ).max()
                    < 1e-12
                )
                paths[axis + str(sign)] = records[1].tolist()
        cal.append(paths)
    assert abs(active(v, (2, 2)) - 2) < 1e-12
    # Swap on an independently drawn bit with the same probability. At the
    # centre the action also agrees, even though the output moves inward.
    mix = [7 / 8, 1 / 8]
    z = 0.0
    cost = 0.0
    for seat, freq in zip((2, 3), mix, strict=True):
        launch = sky.ROOT[:, seat]
        cost += freq * active(launch, (2, 2)) / 16
        for weight, out in ((15 / 16, launch), (1 / 16, swap @ launch)):
            z += weight * freq * (abs(out[2]) ** 2 - abs(out[3]) ** 2)
    assert abs(z - 21 / 32) + abs(cost - 1 / 8) < 1e-12
    return {
        "AC_flag": "1/16",
        "independent_bit_at_centre": {"z": "21/32", "action_over_k_per_AC": "1/8"},
        "activation_slope_over_pi_quarter": "-1/8",
        "launch_poles_displacement": "1/16",
        "determinant": "1",
        "outside_and_inside": cal,
    }


def run():
    db = sky.registration()
    ks = pulses()
    assert abs(ks[0][:, :2] - sky.ROOT[:, :2]).max() < 1e-12
    assert abs(ks[1][:, :2]).max() < 1e-12
    measured = read(ks)
    exact = np.array([[1, 1, 0, 0], [-1, 1, 0, 0], [0, 0, 1, 1]], float) / 2
    assert abs(measured - exact).max() < 1e-12
    # Remove the measurement, invert the CH pulse coherently. No radial move.
    undo = sky.product((3, 3, 3))
    assert abs(read([undo @ sky.product((3,))]) - np.eye(3, 4)).max() < 1e-12
    # Keep only the empty-helper event, reverse that filter on the opposite rail.
    swap = sky.product((2, 2))
    swap /= swap[0, 0]
    rev = swap @ ks[0] @ swap
    assert abs((rev @ ks[0])[2:4, 2:4] - (1 - 1j) * sky.EYE / 2).max() < 1e-12
    assert abs((rev @ ks[0])[:2, :2] - sky.EYE).max() < 1e-12
    r = F(3, 4)
    weights = np.array([float(1 + r), float(1 - r)]) / 2
    for p in (0.0, 0.5, 1.0):
        incoming = np.r_[p / 2, p / 2, (1 - p) * weights]
        cost = sum(
            float(w)
            * (
                active(sky.ROOT[:, j], (3,))
                + active(sky.ROOT[:, 4] * sky.pulses()[3][4, j], (3, 3, 2, 2))
            )
            for j, w in enumerate(incoming)
        )
        click = sum(
            float(w) * np.vdot(ks[1][:, j], ks[1][:, j]).real
            for j, w in enumerate(incoming)
        )
        assert abs(cost - 3 * (1 - p) / 8) + abs(click - (1 - p) / 16) < 1e-12
    r2 = (1 + r) / 2
    d = (1 - r2 * r2) / (1 - r * r)
    sharp = ((1 - r2) / (1 - r)) ** 2
    assert abs(np.linalg.det(measured[:, :3]) - float(sharp)) < 1e-12
    keep = 1 - (1 - r) / 4
    conditional = (r + (1 - r) / 4) / keep
    return {
        **{k: db[k] for k in ("manifest", "extract", "homes")},
        "r": str(r),
        "tagged": tagged(),
        "outward": str(r2),
        "native_map_XYZ1": exact.tolist(),
        "affine_volume_ratio": str(sharp),
        "equal_copy_information_bound": sqrt(float(d)),
        "copies_per_output_if_unit_volume": float(d) ** (-1 / 3),
        "radial_translation_input_per_output": str(1 / d),
        "click_per_AC": str(1 - keep),
        "activation_slope_over_pi_quarter": "-3/8",
        "reversible_empty_helper": {
            "keep_AC": str(keep),
            "r": str(conditional),
            "determinant": str(((1 - conditional**2) / (1 - r**2)) ** 2),
            "AC_both_pass": "1/2",
            "BD_both_pass": "1",
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = run()
    if parser.parse_args().write:
        Path(__file__).with_suffix(".json").write_text(
            json.dumps(data, indent=2) + "\n"
        )
    print(data)
