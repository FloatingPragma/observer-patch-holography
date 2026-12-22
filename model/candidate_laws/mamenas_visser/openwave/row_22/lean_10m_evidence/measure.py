"""Check finite colour premises on frozen bookings from the 10M Visser run."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_defect_catalogue.particle_search import (
    colour_and_nucleons as colour,
)
from model.experiments.mamenas_visser_formation import dynamic_slice as sim

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..archive_colour_families import measure as archive


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json"
SEEDS = (341019, 341027)
SHOTS = 262_144


def bank_words(owner):
    return np.frombuffer(bytes.fromhex(owner["banks_hex"]), dtype="u1").reshape(
        1000, 33
    )


def colour_readout(source, arrival, basis_pairs, weights, rng):
    stock = colour.density(arrival @ source)
    banks = []
    for basis_left, basis_right in basis_pairs:
        basis = arrival @ np.kron(basis_left, basis_right)
        probability = np.diag(basis.conj().T @ stock @ basis).real
        banks.append(counts(rng, probability, SHOTS).tolist())
    estimate = float((np.asarray(banks) * weights).sum() / SHOTS)
    width = float(np.linalg.norm(np.ptp(weights, axis=1)))
    delta = radius(SHOTS, width=width)
    return {
        "ordered_tag_counts": banks,
        "g2_estimate": estimate,
        "g2_interval": [max(0, estimate - delta), min(1, estimate + delta)],
    }


def held_colour(owners, assay_panels):
    modes = colour.pair_modes()
    source = modes["g3"]
    weights = colour.pair_weights()["g2"]
    bases = tuple(product(colour.AXES, repeat=2))
    phase = expm(-1j * np.pi * np.sqrt(2) * modes["g1"].reshape(3, 3) / 4)
    pulse = np.kron(phase, phase.conj())
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    panels = []
    for owner, assay in zip(owners, assay_panels, strict=True):
        if owner["owner"] != assay["owner"]:
            raise ValueError("Colour assays are attached to a different archive owner")
        banks = bank_words(owner)
        for original in assay["triangle_assays"]:
            face, sweep = original["face"], original["sweep"]
            sector_word = owner["sector_word"]
            for seam, edge in enumerate(law.LABELLING):
                local = set(edge) <= set(face)
                same = (sector_word >> edge[0] & 1) == (sector_word >> edge[1] & 1)
                if local and same:
                    break
            else:
                raise ValueError("The registered face has no same-sector seam")
            sector = sector_word >> edge[0] & 1
            mask = int(banks[sweep - 1, seam])
            start = 3 * sector
            rotation = sim.rotation(*edge, mask.bit_count())[
                start : start + 3, start : start + 3
            ]
            np.testing.assert_array_equal(rotation.imag, 0)
            np.testing.assert_allclose(
                rotation.T @ rotation, np.eye(3), atol=2e-13, rtol=0
            )
            mode = source.reshape(3, 3)
            controlled = (pulse @ source).reshape(3, 3)
            np.testing.assert_allclose(mode.T, mode, atol=2e-13, rtol=0)
            np.testing.assert_allclose(controlled.T, -controlled, atol=2e-13, rtol=0)
            action = np.kron(rotation, rotation)
            if abs(np.vdot(modes["g2"], action @ source)) > 2e-13:
                raise ValueError(
                    "Common native turn crosses the symmetric and antisymmetric spaces"
                )
            panels.append(
                {
                    "owner": owner["owner"],
                    "face": face,
                    "sweep": sweep,
                    "same_sector_edge": edge,
                    "sector": sector,
                    "published_mask": mask,
                    "stations": [
                        {
                            "seed": seed,
                            "native_common_turn": colour_readout(
                                source, action, bases, weights, rng
                            ),
                            "supplied_colour_pulse_then_common_turn": colour_readout(
                                pulse @ source, action, bases, weights, rng
                            ),
                        }
                        for seed, rng in zip(SEEDS, rngs, strict=True)
                    ],
                }
            )
    return panels


def flux_observability(owners):
    posted = set()
    gateway_posts = 0
    active_gateways = 0
    negative_signs = 0
    for owner in owners:
        banks = bank_words(owner)
        gateway_posts += banks[:, 30:].size
        active_gateways += int(np.count_nonzero(banks[:, 30:]))
        negative_signs += sum(int(v).bit_count() for v in banks[:, 30:].ravel())
        edges = [*law.LABELLING, *(pair for _, pair in owner["gateways"])]
        for edge, masks in zip(edges, banks.T, strict=True):
            posted.update((*edge, int(v).bit_count()) for v in np.unique(masks))
    leakage = 0.0
    for left, right, booking in sorted(posted):
        turn = sim.rotation(left, right, booking)
        leakage = max(
            leakage,
            float(np.max(np.abs(turn[:3, 3:]))),
            float(np.max(np.abs(turn[3:, :3]))),
        )
    if leakage != 0:
        raise ValueError("An archived one-port turn mixes the two address sectors")
    return {
        "gateway_endpoint_posts": gateway_posts,
        "with_negative_signs": active_gateways,
        "individual_negative_signs": negative_signs,
        "distinct_recorded_ordered_turn_settings": len(posted),
        "max_off_sector_turn_entry": leakage,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = json.loads(gzip.decompress(archive.RECEIPT.read_bytes()))
    run = json.loads(archive.RUN.read_bytes())
    if digest(archive.RUN) != data["source"]["run_sha256"]:
        raise ValueError("Archive run identity differs")
    archive.verify_excerpt(data["excerpts"], run["archive"], data["source"])
    panels = held_colour(data["excerpts"], data["assays"])
    labs = [station for panel in panels for station in panel["stations"]]
    summary = {
        "panels": len(panels),
        "simulated_station_panels": len(labs),
        "nonzero_booked_turn_panels": sum(p["published_mask"] != 0 for p in panels),
        "native_g2_upper": max(r["native_common_turn"]["g2_interval"][1] for r in labs),
        "supplied_g2_lower": min(
            r["supplied_colour_pulse_then_common_turn"]["g2_interval"][0] for r in labs
        ),
        "archive_flux_checks": flux_observability(data["excerpts"]),
        "prior_archive_comparisons": archive.summarize(data["assays"]),
    }
    result = {
        "source_receipt_sha256": digest(archive.RECEIPT),
        "instrument_sha256": digest(Path(__file__)),
        "confidence": 0.99,
        "draws_per_basis_bank": SHOTS,
        "summary": summary,
        "colour_panels": panels,
    }
    text = json.dumps(result, separators=(",", ":"), sort_keys=True) + "\n"
    if args.record:
        with RECEIPT.open("x") as file:
            file.write(text)
    elif RECEIPT.read_text() != text:
        raise ValueError("The held colour and flux receipt differs")
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
