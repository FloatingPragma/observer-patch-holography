"""Measure a prepared colour trace mode and its local spectral response at two separations."""

import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell
from model.experiments.mamenas_visser.__main__ import overlap_records
from model.experiments.mamenas_visser_defect_catalogue.particle_search.colour_and_nucleons import (
    AXES,
    density,
)

HERE = Path(__file__).resolve().parent
CLOCK = HERE.parents[1] / "mamenas_visser/clock_records.json"
EDGE = (0, 1)
SPECTATORS = {"neighbour": 5, "antipode": 3}
SHOTS = 2**18
SEED = 523681
# 6 blind lots x 2 labs, plus 2 sectors x 3 near native appointments and
# 2 extra two-tick arms per sector/lab = 20 spectral estimates. Add up to
# 12 local reference estimates, 4 product controls and 4 SWAP calibration bounds.
MAX_BOUNDS = 52
ALPHA = 0.01 / MAX_BOUNDS
SHIFT = np.roll(np.eye(3), 1, axis=0)
TEMPLATES = [np.linalg.matrix_power(SHIFT, j) / np.sqrt(3) for j in range(3)]
FAMILIES = {1: ["up", "charm", "top"], 0: ["down", "strange", "bottom"]}


def measure(pair_density, axes, rng, active_turn=None):
    """Terminal local colour tags from each station for every enrolled trial."""
    banks = []
    for basis in axes:
        # The spectator measures the conjugate of the active station's basis.
        active_basis = basis if active_turn is None else active_turn @ basis
        frame = np.kron(active_basis, basis.conj())
        chances = np.diag(frame.conj().T @ pair_density @ frame).real
        if chances.min() < -1e-12 or not np.isclose(
            chances.sum(), 1, atol=1e-12, rtol=0
        ):
            raise ValueError("Incomplete pair instrument")
        chances = np.round(chances, 13)
        banks.append(
            rng.multinomial(SHOTS, chances.ravel() / chances.sum())
            .reshape(3, 3)
            .tolist()
        )
    return banks


def read_fidelity(banks):
    counts = np.asarray(banks)
    if (
        counts.shape != (4, 3, 3)
        or np.any(counts < 0)
        or np.any(counts.sum(axis=(1, 2)) != SHOTS)
    ):
        raise ValueError("Four complete local-tag banks are required")
    matched = counts.trace(axis1=1, axis2=2)
    estimate = (matched.sum() / SHOTS - 1) / 3
    radius = np.sqrt(2 * np.log(2 / ALPHA) / (9 * SHOTS))
    bounds = np.clip([estimate - radius, estimate + radius], 0, 1)
    return {
        "equal_tags": matched.tolist(),
        "fidelity": float(estimate),
        "interval": bounds.tolist(),
    }


def positive_angle(fid, ticks):
    # On the specified first lobe, F = [(1 + 2 cos(ticks*g))/3]^2.
    return float(
        np.arccos(np.clip((3 * np.sqrt(np.clip(fid, 0, 1)) - 1) / 2, -1, 1)) / ticks
    )


def pulse(bank, sector, setting, ticks):
    contrast = np.sqrt(bank["phi_estimate"])
    if setting == "native":
        operators = law.seam_kraus(EDGE, contrast)
    elif setting == "common frame":
        vectors, _ = law.port_vectors()
        generators = law.generators(vectors, vectors)
        terms = law.seam_terms(*(generators[p] for p in EDGE))
        operators = law.kraus(law.seam_unitary(terms, contrast))
    else:
        raise ValueError(setting)
    block = slice(3 * sector, 3 * sector + 3)
    rotation = operators[sector][block, block]
    if not np.allclose(rotation.conj().T @ rotation, np.eye(3), atol=1e-12, rtol=0):
        raise ValueError("Sharp-sector branch is not unitary")
    return np.linalg.matrix_power(rotation, ticks)


def reached_turns(booking, sector, setting, ticks, spectator):
    return [
        pulse(booking, b, setting, ticks) if port in EDGE else np.eye(3)
        for port, b in ((0, sector), (spectator, 1 - sector))
    ]


def relabel_control(axes, rng, booking):
    recipes = list(product((0, 1), range(3)))
    lots, key = {}, {}
    for index, i in enumerate(rng.permutation(len(recipes))):
        sector, twist = recipes[int(i)]
        rotation = pulse(booking, sector, "native", 2)
        banks = measure(
            density((rotation @ TEMPLATES[twist]).ravel()),
            axes,
            rng,
            active_turn=rotation,
        )
        readings = read_fidelity(banks)
        # A cyclic permutation of the real-coordinate chart preserves oriented tag difference.
        first = np.asarray(banks[0])
        tags = np.indices((3, 3))
        shifts = [int(first[(tags[0] - tags[1]) % 3 == j].sum()) for j in range(3)]
        lot = f"Q{index + 1:02}"
        lots[lot] = {
            "active_sector": sector,
            "reference_sector": 1 - sector,
            "tag_banks": banks,
            "trace_readout": readings,
            "coordinate_differences": shifts,
            "measured_twist": int(np.argmax(shifts)),
        }
        key[lot] = twist
    return lots, key


def reference_bank(mark, rng):
    words = [w for w in product((0, 1), repeat=3) if sum(w) == mark]
    counts = rng.multinomial(SHOTS, [1 / 3] * 3)
    mu = np.asarray(words).T @ counts / SHOTS
    radius = np.sqrt(np.log(2 / ALPHA) / (2 * SHOTS))
    return {
        "words": ["".join(map(str, w)) for w in words],
        "counts": counts.tolist(),
        "per_port_means": mu.tolist(),
        "interval_half_width": float(radius),
    }


def read_lab(rng, clock, axes):
    banks = {}
    for description, sector in (("opposite", 1), ("same", 0)):
        banks[description] = overlap_records(
            law.SECTORS[0] / 3, law.SECTORS[sector] / 3, rng, SHOTS, alpha=ALPHA
        )
    references = [reference_bank(k, rng) for k in (1, 2)]
    blind, key = relabel_control(axes, rng, banks["opposite"])
    tape = clock["traveller_accepted_bits"]
    appointments = np.flatnonzero(tape)[:3]
    readings = {}
    for sector in (0, 1):
        rows = {}
        settings = [("native", "neighbour", n) for n in (1, 2, 3)]
        settings += [("native", "antipode", 2), ("common frame", "neighbour", 2)]
        for setting, separation, ticks in settings:
            # The spectator is outside EDGE and is held throughout the experiment.
            # Each positive bit triggers the same frozen seam and each zero holds.
            stops = int(appointments[ticks - 1] + 1)
            active, spectator = reached_turns(
                banks["opposite"],
                sector,
                setting,
                sum(tape[:stops]),
                SPECTATORS[separation],
            )
            amplitude = active @ TEMPLATES[0] @ spectator.T
            counts = measure(density(amplitude.ravel()), axes, rng)
            reading = read_fidelity(counts)
            equal_sum = sum(
                np.sum(abs(np.diag(basis.conj().T @ amplitude @ basis)) ** 2)
                for basis in axes
            )
            expected_sum = 1 + 3 * abs(np.trace(amplitude) / np.sqrt(3)) ** 2
            if abs(equal_sum - expected_sum) > 1e-10:
                raise ValueError("Local comparison identity failed")
            row = {
                "separation": separation,
                "ports": [0, SPECTATORS[separation]],
                "accepted": ticks,
                "opportunities": stops,
                "cumulative_booked_squared_contrast": float(
                    ticks * banks["opposite"]["phi_estimate"]
                ),
                "tag_banks": counts,
                "trace_readout": reading,
            }
            rows[f"{setting}/{separation}/{ticks}"] = row
        fit = rows["native/neighbour/2"]["trace_readout"]
        lo, hi = fit["interval"]
        interval = [positive_angle(hi, 2), positive_angle(lo, 2)]

        def survival(g):
            return float(((1 + 2 * np.cos(3 * g)) / 3) ** 2)

        if interval[1] * 3 >= 2 * np.pi / 3:
            raise ValueError("The held prediction crosses a minimum")
        forecast = [survival(interval[1]), survival(interval[0])]
        probe_charge = sector - references[0]["per_port_means"][0]
        partner_charge = (1 - sector) - references[1]["per_port_means"][0]
        readings[str(sector)] = {
            "targets": FAMILIES[sector],
            "conjugate_targets": ["anti-" + n for n in FAMILIES[sector]],
            "material_counts_probe_and_partner": [
                float(probe_charge),
                float(partner_charge),
            ],
            "trials": rows,
            "two_tick_rate": positive_angle(fit["fidelity"], 2),
            "rate_interval_rad_per_accepted_tick": interval,
            "three_tick_forecast_from_two": forecast,
        }
    for sector in (0, 1):
        arms = reached_turns(
            banks["opposite"], sector, "native", 2, SPECTATORS["neighbour"]
        )
        joint = np.kron(*arms)
        independent = joint @ (np.eye(9) / 9) @ joint.conj().T
        observed = measure(independent, axes, rng)
        readings[str(sector)]["independent_colour_control"] = {
            "accepted": 2,
            "tag_banks": observed,
            "trace_readout": read_fidelity(observed),
        }
    return {
        "source_clock_seed": clock["interval_echo_seed"],
        "public_bits_through_three": tape[: appointments[-1] + 1],
        "comparison_banks": banks,
        "material_reference_banks": references,
        "blind_colour_lots": blind,
        "blind_key": key,
        "sector_spectroscopy": readings,
    }


def run():
    clocks = json.loads(CLOCK.read_bytes())["specimens"]
    children = np.random.SeedSequence(SEED).spawn(2)
    frames = [np.eye(3), np.diag([1, 1j, -1]) @ SHIFT]
    if (
        tuple(sorted((0, SPECTATORS["neighbour"]))) not in cell().seams
        or set(cell().neighbours[0]).intersection(
            cell().neighbours[SPECTATORS["antipode"]]
        )
        or SPECTATORS["antipode"] in cell().neighbours[0]
    ):
        raise ValueError("Spectator address calibration disagrees with the carrier")
    labs = [
        read_lab(np.random.default_rng(seed), cl, [frame @ base for base in AXES])
        for seed, cl, frame in zip(children, clocks, frames, strict=True)
    ]
    return {
        "schema": "oph.mv.quark_trace_spectroscopy.v1",
        "seed": SEED,
        "shots_per_setting": SHOTS,
        "booked_seam": list(EDGE),
        "colour_source": "prepared two-triplet trace amplitude I/sqrt(3)",
        "reference": "the spectator station reads the conjugate colour basis",
        "bounds": {
            "simultaneous_confidence_at_least": 0.99,
            "bonferroni_budget": MAX_BOUNDS,
        },
        "labs": labs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="verify the saved record")
    parser.add_argument(
        "--record", action="store_true", help="save the simulation counts"
    )
    args = parser.parse_args()
    if args.check and args.record:
        parser.error("Choose one output mode")
    data = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    path = HERE / "results.json"
    if args.check:
        if data != path.read_text():
            raise SystemExit("The quark detector replay differs from results.json")
        print("All quark trace measurements reproduced.")
    elif args.record:
        path.write_text(data)
    else:
        print(data, end="")


if __name__ == "__main__":
    main()
