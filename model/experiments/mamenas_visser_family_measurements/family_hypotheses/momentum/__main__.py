"""Distinguish spatial winding aliases from internal two-triplet polarization records."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser import defect_field
from model.experiments.mamenas_visser_defect_catalogue.particle_search import (
    colour_and_nucleons as colour,
)
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as rest,
)

HERE = Path(__file__).resolve().parent
SIZE = 16
PORTS = (1, 2, 4, 10, 7)
ORIGINS = ((0, 0, 0), (1, -1, 2))
MASKS = tuple(itertools.product((0, 1), repeat=3))
MODES = tuple(f"g{i}" for i in range(1, 9))
SHOTS = 2**17
JOINT_SHOTS = 2**19
LAB_SEEDS = (701331, 701332)
RADIUS = np.sqrt(2 * np.log(2 * 4096 / 0.01) / SHOTS)


def ramsey(z, rng):
    components = np.array([z.real, z.imag])
    if np.max(abs(components)) > 1 + 1e-10:
        raise ValueError("Ramsey reference exceeds unit visibility")
    p = np.clip((1 + components) / 2, 0, 1).round(12)
    return rng.binomial(SHOTS, p).tolist()


def signed(positive_xy):
    x, y = 2 * np.asarray(positive_xy) / SHOTS - 1
    return complex(x, y)


def winding(mask, origin):
    return tuple((np.array(origin) + SIZE // 2 * np.array(mask)) % SIZE)


def propagation(indices, coin, routed=True):
    first = defect_field.fourier_step(SIZE, indices, coin, routed=routed)
    second = defect_field.fourier_step(
        SIZE, indices, coin, routed=routed, reverse_order=True
    )
    return first, second @ first


def positions_check(indices, coin):
    grid = np.indices((SIZE,) * 3)
    plane = (
        np.exp(2j * np.pi * np.einsum("a,axyz->xyz", indices, grid) / SIZE) / SIZE**1.5
    )
    probe = np.array([1, 2j, -1, 1j]) / np.sqrt(7)
    sheet = plane[..., None] * probe
    residuals = []
    for turn, matrix in enumerate(propagation(indices, coin)):
        sheet = defect_field.sheet_step(
            sheet, coin, routed=True, reverse_order=bool(turn)
        )
        prediction = plane[..., None] * (matrix @ probe)
        residuals.append(float(np.linalg.norm(sheet - prediction)))
    return residuals


def field_read(origin, coin, rng):
    base = propagation(origin, coin)
    parked = propagation(origin, coin, routed=False)
    records, max_error = [], [0.0, 0.0]
    for mask in MASKS:
        indices = winding(mask, origin)
        matrices = propagation(indices, coin)
        read = [ramsey(m[0, 0], rng) for m in matrices]
        park_read = [
            ramsey(m[0, 0], rng) for m in propagation(indices, coin, routed=False)
        ]
        translations = [ramsey(np.exp(2j * np.pi * k / SIZE), rng) for k in indices]
        differences = [
            signed(c) * np.exp(-2j * np.pi * k / SIZE)
            for c, k in zip(translations, origin, strict=True)
        ]
        decoded = [
            int(z.real < 0) if abs(z.real) > np.sqrt(2) * RADIUS else None
            for z in differences
        ]
        for t, m in enumerate(matrices, 1):
            other = (-1) ** (t * sum(mask)) * base[t - 1]
            max_error[t - 1] = max(max_error[t - 1], float(np.max(abs(m - other))))
        records.append(
            {
                "mask": list(mask),
                "indices": [int(i) for i in indices],
                "phase_XY_positive_by_tick": read,
                "parked_phase_XY_positive_by_tick": park_read,
                "translation_XY_positive_by_axis": translations,
                "decoded": decoded,
            }
        )
    baseline = [signed(v) for v in records[0]["phase_XY_positive_by_tick"]]
    largest_even = max(
        abs(signed(r["phase_XY_positive_by_tick"][1]) - baseline[1]) for r in records
    )
    # A host-referenced amplitude distinguishes odd and even parity when its
    # sign along the empirically enrolled origin amplitude resolves zero.
    origin_z = baseline[0]
    axis = origin_z / abs(origin_z) if abs(origin_z) > np.sqrt(2) * RADIUS else 0
    parity = []
    for row in records:
        z = signed(row["phase_XY_positive_by_tick"][0])
        margin = (z * axis.conjugate()).real
        parity.append(int(margin < 0) if abs(margin) > np.sqrt(2) * RADIUS else None)
    park_error = max(
        abs(signed(row["parked_phase_XY_positive_by_tick"][t]) - parked[t][0, 0])
        for row in records
        for t in (0, 1)
    )
    return {
        "origin": list(origin),
        "readings": records,
        "matrix_identity_error_by_tick": max_error,
        "resolved_translations": sum(row["decoded"] == row["mask"] for row in records),
        "odd_tick_parities": parity,
        "largest_even_tick_amplitude_distance": float(largest_even),
        "largest_parked_amplitude_error": float(park_error),
    }


def polarimeter():
    modes = colour.pair_modes()
    tables = []
    for x, y in itertools.product(colour.AXES, repeat=2):
        basis = np.kron(x, y)
        tables.append([abs(basis.conj().T @ modes[g]) ** 2 for g in MODES])
    p = np.asarray(tables)
    if not np.allclose(p.sum(axis=2), 1):
        raise ValueError("incomplete two-triplet polarimeter")
    return p


def joint_probabilities(detectors, recipe):
    if recipe not in {"independent", "locked", "dephased"}:
        raise ValueError("unknown joint preparation")
    stock = np.eye(8) / 8 if recipe != "independent" else np.ones((8, 8)) / 64
    transfer = np.ones((8, 8)) / 8 if recipe == "dephased" else np.eye(8)
    # A corner is a simultaneous translation eigenmode. For coherent
    # controlled translations its three X bits are its three signs.
    return np.einsum("ks,sg,bgo->bko", transfer, stock, detectors)


def infer_joint(counts, weights):
    def infer(selection):
        n = selection.sum(axis=1)
        if np.any(n == 0):
            raise ArithmeticError(
                "a conditional polarimeter setting received zero records"
            )
        frequencies = selection / n[:, None]
        result = {}
        for name, w in weights.items():
            estimate = np.sum(frequencies * w)
            half = np.sqrt(
                np.log(2 * 1024 / 0.01) * np.sum(np.ptp(w, axis=1) ** 2 / n) / 2
            )
            result[name] = [round(float(estimate), 8), round(float(half), 8)]
        return result

    by_sign = [infer(counts[:, k, :]) for k in range(8)]
    diagonal = [r[g] for r, g in zip(by_sign, MODES, strict=True)]
    lower = min(e - h for e, h in diagonal)
    upper = max(e + h for e, h in diagonal)
    if lower > 0.8:
        decision = "locked"
    elif lower >= 0 and upper <= 0.30:
        decision = "no resolved lock"
    else:
        decision = "refused"
    return {
        "signs_in_binary_order": by_sign,
        "unconditional_internal": infer(counts.sum(axis=1)),
        "diagonal_range_with_joint_bounds": [round(lower, 8), round(upper, 8)],
        "decision": decision,
    }


def joint_lots(rng, bank):
    detectors, weights = polarimeter(), colour.pair_weights()
    lots = {}
    for lot, recipe in bank.items():
        probabilities = joint_probabilities(detectors, recipe)
        if not np.allclose(probabilities.sum(axis=(1, 2)), 1, atol=1e-12, rtol=0):
            raise ArithmeticError("a joint detector lost outcomes")
        counts = []
        for panel in probabilities:
            flat = np.maximum(panel.ravel().round(14), 0)
            # Last multinomial component absorbs the floating normalization error.
            counts.append(rng.multinomial(JOINT_SHOTS, flat / flat.sum()).reshape(8, 9))
        counts = np.asarray(counts)
        lots[lot] = {
            "counts_by_basis_parity_local_pair": counts.tolist(),
            **infer_joint(counts, weights),
        }
    return lots


def run():
    excerpt = json.loads(sphere.EXCERPT.read_bytes())
    receipt = json.loads((rest.HERE / "results.json").read_bytes())
    if (
        hashlib.sha256(sphere.EXCERPT.read_bytes()).hexdigest()
        != receipt["source_sha256"]
    ):
        raise ValueError(
            "the archived material source differs from the rest-energy stock"
        )
    if list(PORTS) != [*receipt["ports"], receipt["zero_turn_port"]]:
        raise ValueError("the source addresses changed")
    word, tape = sphere.first_word(excerpt), sphere.steps(excerpt)
    opportunity = []
    for bits in receipt["clock_bits"]:
        hits = np.flatnonzero(bits)[:2]
        if len(hits) != 2:
            raise ValueError("the clock did not record two accepted ticks")
        opportunity.append(
            {
                "accepted_opportunities": (hits + 1).tolist(),
                "clock_bits": bits[: hits[-1] + 1],
            }
        )
    coins, sources = {}, {}
    for port in PORTS:
        service, fired = rest.material(tape, port, word[port], np.sqrt(2.0))
        _, _, coin = rest.modes(service)
        coins[port] = np.kron(np.eye(2), coin)
        sources[str(port)] = {
            "sector": word[port],
            "services": fired,
            "real_space_residuals_held_shift": positions_check(
                winding((1, 0, 1), ORIGINS[1]), coins[port]
            ),
        }
    recipes = ("independent", "locked", "dephased")
    keys = {
        f"L{i + 1}": str(recipe)
        for i, recipe in enumerate(np.random.default_rng(701330).permutation(recipes))
    }
    labs = []
    for seed, clock in zip(LAB_SEEDS, opportunity, strict=True):
        rng = np.random.default_rng(seed)
        rows = {str(p): [field_read(k, coins[p], rng) for k in ORIGINS] for p in PORTS}
        labs.append(
            {
                "seed": seed,
                "clock": clock,
                "field": rows,
                "joint_lots": joint_lots(rng, keys),
            }
        )
    return {
        "schema": "oph.mv.family.spatial-alias.v1",
        "chart_size": SIZE,
        "shots_per_field_quadrature": SHOTS,
        "field_signed_mean_radius_99pct": float(RADIUS),
        "joint_shots_per_analyzer_pair": JOINT_SHOTS,
        "joint_fidelity_format": "estimate, simultaneous half-width",
        "joint_launches_per_lot_per_lab": 16 * JOINT_SHOTS,
        "source_sha256": receipt["source_sha256"],
        "reference_instrument": "controlled walk versus idle bypass",
        "sources": sources,
        "source_key": keys,
        "labs": labs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check",
        action="store_true",
        help="compare full detector banks with the saved receipt",
    )
    args = parser.parse_args()
    data = run()
    path = HERE / "results.json"
    text = json.dumps(data, indent=1, ensure_ascii=False) + "\n"
    if args.check:
        if json.loads(path.read_text()) != data:
            raise SystemExit("Spatial and internal-polarization receipt differs.")
        print("Both stations reproduced every winding and polarization bank.")
    else:
        path.write_text(text)
        print(path)


if __name__ == "__main__":
    main()
