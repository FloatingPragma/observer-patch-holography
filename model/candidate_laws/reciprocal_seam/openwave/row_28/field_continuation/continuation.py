"""Exact continuation of two named Level 202 field readouts, not proper light."""

from argparse import ArgumentParser
from copy import deepcopy
from fractions import Fraction as Q
import json
from pathlib import Path

from sympy import eye, ImmutableMatrix, zeros

from ...row_29.finite_pulse import STEP
from ...row_29.layer2_receiver.native_line import MANIFEST, RELEASE, choose_layout, require
from ...row_29.spatial_carrier import source, prepare_wave


HERE = Path(__file__).resolve().parent
ARCHIVE = Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations")
MENU = ((0, 0, 0), (1, 0, 0), (-1, 0, 0), (0, 0, 1), (1, 0, 1))
STARTS = (1, 13, 31, 59)
SHORT_STARTS = (0, 23, 61)


def as_strings(matrix):
    return [[str(x) for x in row] for row in matrix.tolist()]


def incidence(ordered_faces, seam):
    a, b = seam
    dr, rr = (a, b), (b, a)
    rows = [set(zip(ring, ring[1:] + ring[:1], strict=True)) for ring in ordered_faces]
    return ImmutableMatrix([[int(dr in row) - int(rr in row) for row in rows]])


def infinity_norm(matrix):
    return max(sum(abs(x) for x in row) for row in matrix.tolist())


def coefficients(faces, taps):
    seams = sorted({tuple(sorted(pair)) for ring in faces
                    for pair in zip(ring, ring[1:] + ring[:1], strict=True)})
    d = len(faces)
    h = Q(STEP)
    c = ImmutableMatrix.vstack(*(incidence(faces, seam) for seam in seams))
    gram = c.T * c
    m = 2 * eye(d) - h**2 * gram
    advance = ImmutableMatrix.vstack(ImmutableMatrix.hstack(zeros(d), eye(d)),
                                      ImmutableMatrix.hstack(-eye(d), m))
    energy = ImmutableMatrix.vstack(ImmutableMatrix.hstack(eye(d), -m/2),
                                     ImmutableMatrix.hstack(-m/2, eye(d)))
    require(advance.T * energy * advance == energy, "Changed invariant")
    require(advance.det() == 1 and infinity_norm(m) < 2, "Unstable face contrast")
    # E(0) contrast is 3 C weights, B(0) contrast is 0. Form the
    # B(1), B(2) state without using any measured receiver values.
    z = {}
    for word in MENU:
        first = -3*h*gram*ImmutableMatrix(word)
        z[word] = ImmutableMatrix.vstack(first, m * first)
    diff_energy = min(((z[x]-z[y]).T*energy*(z[x]-z[y]))[0]
                      for i, x in enumerate(MENU) for y in MENU[:i])
    require(diff_energy > 0, "Menu contains equivalent launch states")
    maps = []
    for tap in taps:
        read = h * ImmutableMatrix.hstack(incidence(faces, tap), zeros(1, d))
        rows = ImmutableMatrix.vstack(*(read * advance**k for k in range(2*d)))
        inverse = rows.inv()
        require(inverse * rows == eye(2*d), "Window is not a calibrated inverse")
        gain = infinity_norm(inverse)
        # Determine the strongest decimal threshold certified by the
        # induced quadratic form on this reader's six samples. This is
        # exact computational separation, not measured instrument noise.
        sample_energy = inverse.T * energy * inverse
        factor = sum(abs(x) for x in sample_energy)
        gap = Q(1)
        while factor * gap**2 >= diff_energy:
            gap /= 10
        bound = factor * gap**2
        maps.append({"r": read, "matrix": rows, "inverse_inf_gain": gain, "gap": gap,
                     "sample_energy_absolute_coeff_sum": factor,
                     "max_energy_if_within_gap": bound})
    return gram, advance, energy, z, diff_energy, maps


def compare_native(chart, state, keys, taps, launch, wait, length):
    parked0, stocks, routes, _ = state
    parked = deepcopy(parked0)
    for _ in range(wait):
        parked.step(STEP)
    weights = {face: k for face, k in zip(keys, launch, strict=True) if k}
    active = prepare_wave(chart, parked, stocks, routes, weights) if weights else deepcopy(parked)
    readings = {tap: [] for tap in taps}
    for _ in range(length):
        before = {tap: active.read(*tap) - parked.read(*tap) for tap in taps}
        active.step(STEP)
        parked.step(STEP)
        for tap in taps:
            readings[tap].append(active.read(*tap) - parked.read(*tap) - before[tap])
    return readings


def main(archive):
    chart, keys, _, taps, wiring = choose_layout(archive)
    faces = tuple(tuple(chart.faces[key]) for key in keys)
    gram, step, energy, z, emin, maps = coefficients(faces, taps)
    state = source(chart)
    forecast = {(word, i): [Q((m["r"]*step**k*z[word])[0]) for k in range(max(STARTS)+5)]
                for word in MENU for i, m in enumerate(maps)}
    cases, blocks, shifts = [], 0, 0
    for word in MENU:
        native = compare_native(chart, state, keys, taps, word, 0, max(STARTS)+5)
        for i, tap in enumerate(taps):
            for n in STARTS:
                window = native[tap][n-1:n+5]
                require(window == forecast[word, i][n-1:n+5], "Held native window changed")
                decoded = maps[i]["matrix"].inv() * ImmutableMatrix(window)
                require(decoded == step**(n-1)*z[word], "Readout missed its held continuation")
                blocks += 1
                cases.append({"launch": word, "tap": tap, "first_increment": n,
                              "parked_subtracted_increment_block": window})
        for wait in SHORT_STARTS:
            delayed = compare_native(chart, state, keys, taps, word, wait, 6)
            for i, tap in enumerate(taps):
                require(delayed[tap] == forecast[word, i][:6], "Same launch has altered after a parked wait")
                shifts += 1
    for i, tap in enumerate(taps):
        for n in STARTS:
            for index, x in enumerate(MENU):
                for y in MENU[:index]:
                    require(max(abs(a-b) for a, b in zip(forecast[x, i][n-1:n+5],
                                forecast[y, i][n-1:n+5], strict=True)) > maps[i]["gap"],
                            f"Held launch confusable at {tap}")
    # A declared read blackout preserves a real early report but cannot
    # supply any valid six-sample window after it takes effect.
    blackout_word = (1, 0, 0)
    first_energy = (z[blackout_word].T*energy*z[blackout_word])[0]
    require(first_energy > 0 and all(m["matrix"].inv()*zeros(6, 1) == zeros(6, 1) for m in maps),
            "Reader blackout not separated by the invariant")
    return {
        "release": RELEASE, "manifest_sha256": MANIFEST, "wiring_sha256": wiring,
        "faces": faces, "source_menu_left_centre_right_circuit_windings": MENU,
        "receivers_oriented_seams": taps, "face_step": STEP, "face_gram": as_strings(gram),
        "advance_and_energy_invariant": {"advance": as_strings(step), "energy": as_strings(energy)},
        "min_menu_pair_energy": emin,
        "windows": [{"determinant": e["matrix"].det(), "matrix": as_strings(e["matrix"]),
                     "inverse_inf_gain": e["inverse_inf_gain"],
                     "proven_strict_gap_bound_native_flux_units": e["gap"],
                     "sample_energy_absolute_coeff_sum": e["sample_energy_absolute_coeff_sum"],
                     "max_energy_if_within_gap": e["max_energy_if_within_gap"]} for e in maps],
        "held_native_windows": blocks, "held_native_block_receipts": cases,
        "late_launch_blocks_compared": shifts, "parked_waits_before_launch": SHORT_STARTS,
        "blanked_receiver_control": {"decoded_energy": "0", "launched_energy": str(first_energy),
                                     "effect": "A readout erasure is not an allowed free field continuation."},
        "scope": "Fixed commissioned native face chart and materials, sharp exact increments, no proper clock, no optical horizon claim."
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(main(args.archive), default=str, indent=2, allow_nan=False) + "\n"
    receipt = HERE / "continuation.json"
    if args.verify:
        require(receipt.read_text() == result, "Continuation receipt changed")
        print("Verified 40 held local windows, 30 shifted launch windows and the all-checkpoint separation certificate.")
    elif args.write:
        receipt.write_text(result)
    else:
        print(result, end="")
