"""Read a marked-and-clear orbital correlation across two native seam addresses."""

import argparse
from itertools import product
import json
from math import comb
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ...row_11.large_slice.lepton_search import spectator_work_meter as enroll
from ...row_11.large_slice.lepton_search.native_charge_release.measure import stock

HERE = Path(__file__).parent
RECORDS = HERE / "records.json"
EDGES = ((1, 8), (5, 9))
DAYS = (1, 2, 1000)
SHOTS = 2**19
EPS = 3e-13
SIGNS = (1, -1)
EXCHANGE_AXES = ((0, 2), (1, 3))
KEEP = np.eye(6)
MARKED_SECTOR = np.diag([0, 0, 0, 1, 1, 1])


def calibration():
    owners, words, rays, capture = enroll.enrolled()
    lab = enroll.lab
    assert int(words[0]) == 1 << 8
    mark = lab.first_internal(owners)[2][0, 8, :, :2]
    np.testing.assert_allclose(mark[:, 0], rays[0, 8], atol=EPS)
    host = rays[0, 5]
    axis = rays[0, 9] - (host @ rays[0, 9]) * host
    axis /= np.linalg.norm(axis)
    clear = np.stack((axis, np.cross(host, axis)), axis=1)
    np.testing.assert_allclose(clear.T @ host, 0, atol=EPS)
    np.testing.assert_allclose(clear.T @ clear, np.eye(2), atol=EPS)
    labels = np.stack((stock(1, mark[:, 0]), stock(1, mark[:, 1])))
    tags = np.stack((stock(0, clear[:, 0]), stock(0, clear[:, 1])))
    waiting = (stock(0, rays[0, 1]), stock(0, host))
    capture_data = json.loads(lab.RECEIPT.read_bytes())["capture"]
    seams = [lab.law.LABELLING.index(edge) for edge in EDGES]
    words = {
        str(day): [
            int.from_bytes(
                bytes.fromhex(capture_data[f"sign{day}"])[s : s + 1], "little"
            )
            for s in seams
        ]
        for day in DAYS
    }
    return labels, tags, waiting, words, capture, str(owners[0])


def prepared(labels, tags, waiting, phase):
    first, second = (
        np.einsum("a,b,c,d->abcd", m, n, *waiting)
        for m, n in zip(labels, tags, strict=True)
    )
    # Erasing a relative phase retains the same orbital populations.
    if phase == 0:
        return [first / np.sqrt(2), second / np.sqrt(2)]
    return [(first + phase * second) / np.sqrt(2)]


def exchange(psi, indices, sign):
    return (psi + sign * psi.swapaxes(*indices)) / 2


def turn_axis(psi, matrix, axis):
    return np.moveaxis(np.tensordot(matrix, psi, axes=(1, axis)), 0, axis)


def local_turn(psi, turns):
    for pair, matrix in zip(EXCHANGE_AXES, turns, strict=True):
        for axis in pair:
            psi = turn_axis(psi, matrix, axis)
    return psi


def normsq(psi):
    return float(np.vdot(psi, psi).real)


def native_turns(a, b):
    return [
        enroll.lab.sim.rotation(*edge, n) for edge, n in zip(EDGES, (a, b), strict=True)
    ]


def canonical(analyzers, direction, move):
    mark, clear, wait = analyzers
    roots = [prepared(mark, clear, wait, phase)[0] for phase in SIGNS]
    permutations = [(2, 3, 0, 1)] if direction < 0 else []
    for yes, pair in zip(move, EXCHANGE_AXES, strict=True):
        if yes:
            permutation = list(range(4))
            permutation[pair[0]], permutation[pair[1]] = pair[::-1]
            permutations.append(permutation)
    for perm in permutations:
        roots = [root.transpose(perm) for root in roots]
    return roots


def split_mask(analyzers, direction, move, psi):
    _, tags, _ = analyzers
    tagged_clear = tags.T @ tags.conj()
    for idx, (pair, level) in enumerate(
        zip(EXCHANGE_AXES, (MARKED_SECTOR, tagged_clear), strict=True)
    ):
        first, second = pair
        dest = second if direction > 0 else first
        psi = turn_axis(psi, level if move[idx] else KEEP - level, dest)
    return psi


def outcomes(waves, analyzers, turns, arm, direction):
    if direction < 0:
        waves = [wave.transpose(2, 3, 0, 1) for wave in waves]
    laws = {}
    menu = (
        ((1, -1), (1, -1))
        if arm == "retained"
        else (((1, -1), (0,)) if arm == "neutral_parked" else ((0,), (0,)))
    )
    for s, t in product(*menu):
        current = waves
        for pair, sign in zip(EXCHANGE_AXES, (s, t), strict=True):
            if sign:
                current = [exchange(w, pair, sign) for w in current]
        applied = [
            matrix if arm == "ordinary" or sign == -1 else KEEP
            for matrix, sign in zip(turns, (s, t), strict=True)
        ]
        delivery = [local_turn(w, applied) for w in current]
        tables = []
        for move in product((0, 1), repeat=2):
            before_axes = [m.conj().T for m in applied]
            output = [local_turn(w, before_axes) for w in delivery]
            outputs = [split_mask(analyzers, direction, move, w) for w in output]
            total = sum(map(normsq, outputs))
            readings = [
                sum(abs(np.vdot(ray, w)) ** 2 for w in outputs)
                for ray in canonical(analyzers, direction, move)
            ]
            missed = total - sum(readings)
            assert missed > -EPS
            tables.append([*readings, max(0, missed)])
        laws[f"{s},{t}"] = tables
    table = np.array(list(laws.values()))
    np.testing.assert_allclose(table.sum(), sum(map(normsq, waves)), atol=EPS)
    return laws, table


def check_phase(analyzers, turns, phase, arm, direction):
    waves = prepared(*analyzers, phase)
    laws, table = outcomes(waves, analyzers, turns, arm, direction)
    p = table.sum(axis=0)
    expected = {
        "retained": [1 / 4] * 4,
        "ordinary": [1, 0, 0, 0],
        "neutral_parked": [1 / 2, 0, 1 / 2, 0],
    }[arm]
    np.testing.assert_allclose(p.sum(axis=1), expected, atol=EPS)
    expected_tags = (
        [1 / 2, 1 / 2] if phase == 0 else [int(phase == 1), int(phase == -1)]
    )
    np.testing.assert_allclose(p[:, :2], np.outer(expected, expected_tags), atol=EPS)
    return laws, table


def blank_control(analyzers, turns):
    # Blank the mark with the archive's clear host while retaining the
    # clear companion's independently recognized two-line aperture.
    labels, tags, waiting = analyzers
    blank_mark = waiting[0]
    wave = np.einsum("a,b,c,d->abcd", blank_mark, tags[0], *waiting)
    laws, table = outcomes([wave], analyzers, turns, "retained", 1)
    np.testing.assert_allclose(table.sum(axis=(0, 2)), [1 / 2, 1 / 2, 0, 0], atol=EPS)
    np.testing.assert_allclose(table[:, :, :2], 0, atol=EPS)
    return laws, table


def acquire():
    labels, tags, wait, books, capture, owner = calibration()
    analyzers = labels, tags, wait
    matched, crossed = (prepared(*analyzers, sign)[0] for sign in SIGNS)
    for axis in range(4):
        a, b = (np.moveaxis(w, axis, 0).reshape(6, -1) for w in (matched, crossed))
        np.testing.assert_allclose(a @ a.conj().T, b @ b.conj().T, atol=EPS)
    # Both ordinary comparisons have orthogonal incoming stocks on each
    # seam, for every branch of the two-stock preparation. Each bank is fair.
    # The first ordinary delivery acts only on the first comparison's ports,
    # so it cannot change the second bank's minus probability.
    odds = np.array([comb(8, n) / 256 for n in range(9)])
    fresh_tables = []
    for a, b in product(range(9), repeat=2):
        turns = native_turns(a, b)
        _, ordinary = check_phase(analyzers, turns, 1, "ordinary", 1)
        check_phase(analyzers, turns, 1, "retained", 1)
        fresh_tables.append(odds[a] * odds[b] * ordinary[0])
    fresh = {}
    for seed in (240839, 240841):
        bank = counts(np.random.default_rng(seed), fresh_tables, SHOTS)
        assert bank[:, 0, 0].sum() == SHOTS
        np.testing.assert_allclose(
            bank[:, 0, 0].reshape(9, 9) / SHOTS,
            np.outer(odds, odds),
            atol=radius(SHOTS),
            rtol=0,
        )
        fresh[str(seed)] = bank[:, 0, 0].reshape(9, 9).tolist()
    panels = {}
    for day, masks in books.items():
        turn = native_turns(*(mask.bit_count() for mask in masks))
        arms = {}
        for name, phase, mode, direction in (
            ("ordinary_matched", 1, "ordinary", 1),
            ("ordinary_reversed", -1, "ordinary", -1),
            ("retained_matched", 1, "retained", 1),
            ("retained_crossed", -1, "retained", 1),
            ("retained_line_copied", 0, "retained", 1),
            ("retained_reversed", 1, "retained", -1),
            ("neutral_parked", 1, "neutral_parked", 1),
            ("source_blank", 0, "blank", 1),
        ):
            exact, table = (
                blank_control(analyzers, turn)
                if mode == "blank"
                else check_phase(analyzers, turn, phase, mode, direction)
            )
            samples = []
            for seed in (240816, 240823):
                rng = np.random.default_rng([seed, int(day), len(arms)])
                bank = counts(rng, table, SHOTS)
                assert np.max(abs(bank / SHOTS - table)) < radius(SHOTS)
                pooled = bank.sum(axis=0)
                margin = radius(SHOTS)
                for match, counter in zip(pooled, table.sum(axis=0), strict=True):
                    assert np.max(abs(match / SHOTS - counter)) < margin
                samples.append({"seed": seed, "observations": bank.tolist()})
            clean = {key: np.round(value, 12).tolist() for key, value in exact.items()}
            arms[name] = {
                "launch_direction": direction,
                "law_by_booking_signs": clean,
                "stations": samples,
            }
        panels[day] = {"archive_banks": masks, "arms": arms}
    return {
        "core_row": int(enroll.lab.ROWS[0]),
        "owner_address": owner,
        "capture_sha256": capture,
        "design_sha256": digest(HERE / "DESIGN.md"),
        "contacts": EDGES,
        "left_ports": [8, 9],
        "right_ports": [1, 5],
        "starts": SHOTS,
        "simultaneous_rate_error": radius(SHOTS),
        "local_flux_axes": ["neither", "clear_only", "marked_only", "both"],
        "joint_orbital_parity_axes": ["matched", "crossed", "outside_both"],
        "booking_sign_zero_means_posted_or_parked": True,
        "fresh_ordinary_two_minus_count_menus_with_matched_tag_remaining_at_source": fresh,
        "held_settings": panels,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    payload = json.dumps(acquire(), indent=2, allow_nan=False) + "\n"
    if args.write:
        RECORDS.write_text(payload)
    elif RECORDS.read_text() != payload:
        raise ValueError("The held boundary comparisons differ from their receipt")
    print("Verified the three held booking words and all 81 settings.")


if __name__ == "__main__":
    main()
