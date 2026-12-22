"""Read connected placement phases on the archived separated marks."""

import argparse
import gzip
from itertools import product
import json
from math import asin, atan2, hypot
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..local_rest_work import measure as local
from ..pair_removal_spectroscopy import native_reference as native
from ..released_energy_receiver import control_reset as reset

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json"
SEEDS = (202971, 202987)
STARTS = 2**22
STEP = 0.23
SIGNS = (1, -1)
ANCHORS = tuple(product((1, 2), repeat=2))
PLACEMENT = np.broadcast_to(~local.MARKED[:, None], (6, 6)).astype(int)
ONE_MARK = native.TOTAL == 1


def table_menu():
    active = np.arange(3) == 0
    reference = ~active
    pair = STEP * np.outer(active, active)
    one_reference = np.zeros((3, 3))
    one_reference[1, 2] = STEP
    local_a = np.array([0.06, -0.20, 0.16])
    local_b = np.array([0.21, -0.08, 0.07])
    return {
        "registered": np.zeros((3, 3)),
        "inventory_phase": np.full((3, 3), 0.73),
        "independent_address_phases": local_a[:, None] + local_b[None, :],
        "active_pair": pair,
        "specific_reference_pair": one_reference,
        "alternative_assignment": (
            STEP * np.outer(reference, reference)
            + STEP * (active[:, None].astype(float) + active[None, :] - 1)
        ),
    }


def pair_preparation(item, owner, alternative):
    source = int(item[0].rsplit("/", 1)[1])
    reference = sorted(
        q if p == source else p for p, q in candidate.LABELLING if source in (p, q)
    )[alternative - 1]
    seam = tuple(sorted((source, reference)))
    _, turns = local.singleton.instrument(seam, "native")
    wave = np.outer(*local.input_stock(item, 1))
    arms = [
        turn @ native.project_sign(wave, 0, 1, sign) @ turn.T
        for sign, turn in zip(SIGNS, turns, strict=True)
    ]
    for arm in arms:
        np.testing.assert_allclose(arm[~ONE_MARK], 0, atol=1e-14)
        np.testing.assert_allclose(native.normsq(arm), 0.5, atol=1e-14)
    return {"owner": owner, "source": source, "reference": reference, "arms": arms}


def outcome_law(left, right, phases, quadrature):
    """Each bank keeps B opening sign, selected placement, A opening sign and A read."""
    plate = np.where(PLACEMENT, quadrature, 1)
    energy = phases[PLACEMENT[:, :, None, None], PLACEMENT[None, None, :, :]]
    dwell = np.exp(-1j * energy)
    probabilities = np.zeros((2, 2, 2, 2))
    for sign_b, place_b, sign_a in product(range(2), repeat=3):
        # B may keep its mark at the source or move it. Both branches count.
        held = right["arms"][sign_b] * (PLACEMENT == place_b)
        before = np.multiply.outer(left["arms"][sign_a] * plate, held) * dwell
        np.testing.assert_allclose(before[~ONE_MARK], 0, atol=1e-14)
        np.testing.assert_allclose(before[:, :, ~ONE_MARK], 0, atol=1e-14)
        for k, terminal in enumerate(SIGNS):
            wave = native.project_sign(before, 0, 1, terminal)
            probabilities[sign_b, place_b, sign_a, k] = native.normsq(wave)
    np.testing.assert_allclose(probabilities.sum(axis=-1), 1 / 8, atol=2e-14)
    for b in (0, 1):
        d = phases[1, b] - phases[0, b]
        expected = np.real(quadrature * np.exp(-1j * d))
        observed = 2 * sum(
            probabilities[:, b, opening, terminal].sum()
            * SIGNS[opening]
            * SIGNS[terminal]
            for opening, terminal in product(range(2), repeat=2)
        )
        np.testing.assert_allclose(observed, expected, atol=2e-14)
    return probabilities


def interval_from_counts(x, y, placement):
    sign_matrix = np.outer(SIGNS, SIGNS)
    reduced = [n[:, placement, :, :].sum(axis=0) for n in (x, y)]
    means = [float((n * sign_matrix).sum() / n.sum()) for n in reduced]
    errors = [radius(int(n.sum()), width=2) for n in reduced]
    measured = atan2(means[1], means[0])
    # A vector of unit norm in the principal window rotates by at most
    # arcsine of the Euclidean bound on its measured displacement.
    error = asin(hypot(*errors))
    return [measured, measured - error, measured + error]


def switch(words):
    """Keep actual before, borrowed and reset rungs for each public-sign word."""
    records = []
    for minus in words:
        borrowed = reset.shuttle(reset.READY, 0) if minus else reset.READY
        after = reset.shuttle(borrowed, 0) if minus else borrowed
        assert after == reset.READY
        records.append([reset.READY, borrowed, after])
    return records


def acquire(archive_folder=None):
    receipt = json.loads(gzip.decompress(local.singleton.ARCHIVE.read_bytes()))
    protocol = json.loads(local.PROTOCOL.read_bytes())
    assert digest(local.PROTOCOL) == receipt["protocol_sha256"]
    if archive_folder:
        assert local.extract.extract(archive_folder) == receipt
        assert (
            archive_folder / "protocol.json"
        ).read_bytes() == local.PROTOCOL.read_bytes()
    a, b = local.pick_sources(receipt)
    owners = [int(source[0].split("/")[1]) for source in (a, b)]
    assert owners == [185, 1642]
    geometry = local.topology(protocol, owners)
    phase_tables = table_menu()
    stations = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        control_clocks = {
            "phase_standard": reset.clock(rng, STEP),
            "A_sign_controller": reset.clock(rng, reset.GAP),
            "B_sign_controller": reset.clock(rng, reset.GAP),
        }
        panels = {}
        for preparation, second in (("archived_distinct", b), ("matched_repeat", a)):
            by_setting = {}
            for j, k in ANCHORS:
                left = pair_preparation(a, owners[0], j)
                right = pair_preparation(second, owners[1], k)
                modes = {}
                laws = {}
                for mode, table in phase_tables.items():
                    phases = table[np.ix_((0, j), (0, k))]
                    laws[mode] = [
                        outcome_law(left, right, phases, plate) for plate in (1, 1j)
                    ]
                    x, y = [counts(rng, p, STARTS) for p in laws[mode]]
                    phase = [interval_from_counts(x, y, place) for place in (0, 1)]
                    difference = [
                        phase[1][0] - phase[0][0],
                        phase[1][1] - phase[0][2],
                        phase[1][2] - phase[0][1],
                    ]
                    target = float(
                        phases[1, 1] - phases[0, 1] - phases[1, 0] + phases[0, 0]
                    )
                    assert difference[1] <= target <= difference[2]
                    if target > 0:
                        assert difference[1] > 0
                    modes[mode] = {
                        "quadrature_counts": [x.tolist(), y.tolist()],
                        "A_relative_phase_at_B_source_and_reference": phase,
                        "connected_phase": difference,
                    }
                np.testing.assert_allclose(
                    laws["registered"], laws["inventory_phase"], atol=2e-14
                )
                np.testing.assert_allclose(
                    laws["active_pair"], laws["alternative_assignment"], atol=2e-14
                )
                by_setting[f"{j}{k}"] = {
                    "ports": [
                        [left["source"], left["reference"]],
                        [right["source"], right["reference"]],
                    ],
                    "modes": modes,
                }
            panels[preparation] = by_setting
        stations.append(dict(seed=seed, clocks=control_clocks, preparations=panels))
    return {
        "sources": [a[0], b[0]],
        "formation_excerpt_sha256": digest(local.singleton.ARCHIVE),
        "protocol_sha256": digest(local.PROTOCOL),
        "instrument_design_sha256": digest(HERE / "DESIGN.md"),
        "geometry": geometry,
        "starts_per_quadrature": STARTS,
        "outcome_axes": [
            "B opening sign",
            "B placement",
            "A opening sign",
            "A final sign",
        ],
        "switch_word_rungs": [
            {"minus_word": word, "rungs": switch(word)}
            for word in product(range(2), repeat=3)
        ],
        "stations": stations,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    payload = (
        json.dumps(acquire(args.archive), allow_nan=False, separators=(",", ":")) + "\n"
    )
    if args.write:
        RECEIPT.write_text(payload)
    elif RECEIPT.read_text() != payload:
        raise SystemExit("Compensated-pair replay differs")
    print("Verified four compensated phase contrasts on both source preparations.")


if __name__ == "__main__":
    main()
