"""Measure material charge and conditional colour, exchange and work records on one source."""

import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_family_measurements.assignments.colour_matter import (
    __main__ as source,
)
from model.experiments.mamenas_visser_family_measurements.electron_prediction.encoding import (
    __main__ as meter,
)
from model.experiments.mamenas_visser_family_measurements.gauge_symmetry.__main__ import (
    actions,
)
from model.experiments.mamenas_visser_family_measurements.quarks.mass.__main__ import (
    work_transfer,
)


HERE = Path(__file__).resolve().parent
GRID = tuple(range(5, 14))


def loop():
    for _, u, v in actions():
        if abs(np.trace(u) - (1 + 2 * np.cos(2 * np.pi / 5))) < 1e-10:
            return u, v
    raise ValueError("No physical one-fifth turn")


def parity_exchange(v, rng):
    # Each occupied port is a distinct fermionic mode with a three-colour chart.
    n = v.ndim
    coords = list(product(range(3), repeat=n))
    weights = np.abs(v.ravel()) ** 2
    overlap = 0.0
    for a, wa in zip(coords, weights, strict=True):
        for b, wb in zip(coords, weights, strict=True):
            final = [3 * (n + j) + z for j, z in enumerate(a)] + [
                3 * j + z for j, z in enumerate(b)
            ]
            inversions = sum(x > y for k, x in enumerate(final) for y in final[k + 1 :])
            overlap += (-1) ** inversions * wa * wb
    return {
        "CAR_dark": meter.binary((1 - overlap) / 2, rng),
        "address_swap_dark": meter.binary((1 - np.sum(weights) ** 2) / 2, rng),
    }


def charge(word, host_marks, ref, rng):
    q = sum(word) - len(word) * host_marks / 3
    # The meter couples to the counted sector marks and subtracts the host mean.
    sign = np.prod([np.exp(1j * meter.PHI * b) for b in word]) * np.exp(
        -1j * meter.PHI * len(word) * host_marks / 3
    )
    return {**meter.signed_charge(sign, ref, rng), "nominal_material_q": q}


def overlap(v, gates):
    u = gates[0]
    for g in gates[1:]:
        u = np.kron(u, g)
    return np.vdot(v.ravel(), u @ v.ravel())


def lot(v, word, ref, rng, native):
    n = len(word)
    v = v.reshape((3,) * n)
    v = v / np.linalg.norm(v)
    # A common traceless phase plate is an explicitly supplied SU(3) operation.
    plate = np.diag(np.exp(1j * np.array([0.8, -0.8, 0.0])))
    trace = source.measure.DET
    colour = {}
    if n == 3:
        for label, gates in [
            ("coherent common SU3", [plate] * 3),
            ("one conjugated leg", [plate, plate, plate.conj()]),
        ]:
            tensor = source.measure.tensor(gates)
            f = float(abs(np.vdot(trace, tensor @ v.ravel())) ** 2)
            # Full local colour tomography of the address-matched accepted stocks.
            read = source.colour_readout(
                (tensor @ v.ravel()).reshape(3, 3, 3), 1.0, rng, native
            )
            colour[label] = {
                "determinant": read["determinant_interval"],
                "tag_counts": read["counts_by_settings"],
                "ideal": f,
            }
    else:
        # A real single-port colour stock has equal probabilities for complex-conjugate
        # plates under a real detector. The calibrated quadrature separates their signs.
        colour["fundamental_plate"] = meter.phase(overlap(v, [plate]), rng)
        colour["conjugate_plate"] = meter.phase(overlap(v, [plate.conj()]), rng)
    turns = loop()
    repeat = [np.linalg.matrix_power(turns[b], 5) for b in word]
    return {
        "word": "".join(map(str, word)),
        "charge_one_mark": charge(word, 1, ref, rng),
        "charge_two_mark": charge(word, 2, ref, rng),
        "colour": colour,
        "native_five_turn_dark": meter.binary((1 - overlap(v, repeat).real) / 2, rng),
        "exchange": parity_exchange(v, rng),
    }


def write():
    old = json.loads((source.HERE / "results.json").read_text())
    paths = source.paths(old["source_excerpt"])
    ret = []
    for lab in (0, 1):
        rng = np.random.default_rng([803314, lab])
        ref = meter.phase(np.exp(1j * meter.PHI), rng)
        labs = {
            "unit_charge_reference": ref,
            "one_mark_face_counts": rng.multinomial(meter.SHOTS, [1 / 3] * 3).tolist(),
            "two_mark_face_counts": rng.multinomial(meter.SHOTS, [1 / 3] * 3).tolist(),
            "cohorts": {},
        }
        for total in (1, 2):
            _, sites, word, stocks = paths[total]
            retained, _ = source.alternating(
                source.measure.tensor(stocks).reshape((3,) * 3), 12
            )
            retained /= np.linalg.norm(retained)
            # Choose one clear and one marked constituent from the same selected routes.
            i = word.index(total - 1)
            for name, v, bits in [
                ("unmarked" if total == 1 else "marked", stocks[i], (word[i],)),
                ("neutral triple" if total == 1 else "charged triple", retained, word),
            ]:
                primary = lot(v, bits, ref, rng, lab)
                anti = lot(v.conj(), tuple(1 - b for b in bits), ref, rng, lab)
                row = {
                    "sites": sites if v.ndim == 3 else [sites[i]],
                    "material": primary,
                    "complemented": anti,
                }
                if v.ndim == 3:
                    f = float(abs(np.vdot(source.measure.DET, v.ravel())) ** 2)
                    lines = {}
                    for tag, gap in (
                        ("uncoupled", None),
                        ("equal", 8),
                        ("split", 8 if total == 1 else 11),
                    ):
                        bins = [
                            meter.binary(
                                f * work_transfer(t, gap) if gap is not None else 0.0,
                                rng,
                            )
                            for t in GRID
                        ]
                        lines[tag] = {
                            "counts": [b["hits"] for b in bins],
                            "coincidence_grid_lines": [
                                t
                                for t, b in zip(GRID, bins, strict=True)
                                if b["interval"][0] > 0.3
                            ],
                        }
                    row["work_positive_controls"] = lines
                labs["cohorts"][name] = row
        ret.append(labs)
    return {
        "schema": "oph.mv.colour_matter_properties.v1",
        "shots": meter.SHOTS,
        "grid": GRID,
        "labs": ret,
        "sector_pointer": "N minus number of sites times host mark density, same positive pointer in both orientations",
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    raw = json.dumps(write(), separators=(",", ":"), allow_nan=False) + "\n"
    path = HERE / "results.json"
    if args.check:
        if raw != path.read_text():
            raise SystemExit("Matter property records differ")
        print("Matter property records reproduced.")
    else:
        path.write_text(raw)


if __name__ == "__main__":
    main()
