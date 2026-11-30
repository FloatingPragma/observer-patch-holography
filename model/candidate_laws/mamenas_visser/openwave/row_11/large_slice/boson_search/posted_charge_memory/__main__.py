"""Read charge, flux and weak order through held posted service words."""

import argparse
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ..charged_address_doublet.__main__ import (
    LAUNCHES,
    LINK,
    RIGHT_LOAD,
    READER_TAGS,
    clean,
    close,
    escape,
    fractional,
    phase,
    power,
    prepare,
)
from ..vertex_or_transient.__main__ import verify
from ...lepton_search.direct_x_arrival import booking, work
from ...lepton_search.electron_spin_charge import charge_readout
from ...lepton_search.persistent_x_loop.__main__ import archive_panels
from ...lepton_search.shared_gauge_link.__main__ import SHAPE, dressed_exchange, tag


RECEIPT = Path(__file__).with_name("receipt.json")
PORTS = (8, 9)
LOAD_LEFT = np.broadcast_to((np.arange(6) // 3)[:, None, None], SHAPE).ravel()
GAUSS_MISMATCH = (LOAD_LEFT + LINK != 1) | (RIGHT_LOAD != LINK)


def booked_words():
    panels, archive = archive_panels()
    capture = json.loads(work.lab.RECEIPT.read_bytes())["capture"]
    words = []
    for sweep, _, _, held_suffix in panels:
        saved = bytes.fromhex(capture[f"sign{sweep}"])[:33]
        order = range(30) if sweep % 2 else reversed(range(30))
        visits = [(tuple(map(int, work.lab.law.LABELLING[j])), saved[j]) for j in order]
        assert all(saved[j if j < 30 else 31] == value for j, value in held_suffix)
        visits.append(((work.lab.PORTS[0],), saved[31]))
        word = [(pair, byte) for pair, byte in visits if set(pair).intersection(PORTS)]
        assert len(word) == 10
        words.append((sweep, word))
    return words, archive


def local_factors(word):
    factors = [np.eye(6, dtype=complex), np.eye(6, dtype=complex)]
    for pair, byte in word:
        geometry = work.lab.PORTS if len(pair) == 1 else pair
        turn = work.lab.sim.rotation(*geometry, byte.bit_count())
        close(turn[:3, 3:], 0)
        close(turn[3:, :3], 0)
        for i, port in enumerate(PORTS):
            if port in pair:
                factors[i] = turn @ factors[i]
    return factors


def apply(columns, factors):
    wave = columns.reshape((*SHAPE, columns.shape[1]))
    return np.einsum("ai,bj,ijkc->abkc", *factors, wave).reshape(columns.shape)


def charge_flux(wave):
    left_to_right = wave[:, 0]
    right_to_left = wave[:, 1]
    return np.array(
        [
            sum(abs(left_to_right[RIGHT_LOAD == 1]) ** 2),
            sum(abs(right_to_left[RIGHT_LOAD == 0]) ** 2),
        ]
    ), np.array(
        [
            sum(abs(left_to_right[(RIGHT_LOAD == 1) & (LINK == 1)]) ** 2),
            sum(abs(right_to_left[(RIGHT_LOAD == 0) & (LINK == 0)]) ** 2),
        ]
    )


def arm_read(wave):
    charge, charge_and_flux = charge_flux(wave)
    return {
        "offered_probability": power(wave),
        "opposite_address_charge": charge,
        "opposite_address_charge_and_compensated_flux": charge_and_flux,
        "Gauss_mismatch": power(wave[GAUSS_MISMATCH]),
    }


def panel(word, code, y_code, blank, perm):
    # Freeze both posted setting blocks. A first then B is the archive order.
    a, b = local_factors(word[:5]), local_factors(word[5:])
    ab = [right @ left for left, right in zip(a, b, strict=True)]
    ba = [left @ right for left, right in zip(a, b, strict=True)]
    launches = code @ LAUNCHES
    terminal = apply(code, ab)
    ordinary = apply(launches, ab)
    reversed_blocks = apply(launches, ba)
    close(power(ordinary), 1)
    close(escape(terminal, ordinary), 0)

    first_port = next(port for port in word[0][0] if port in PORTS)
    first_load = LOAD_LEFT if first_port == PORTS[0] else RIGHT_LOAD
    recorded = []
    for sector in (0, 1):
        # Keep the charge-sector outcome of the first addressed code port.
        # The recorded branch probabilities are conditional on fixed settings.
        mask = first_load == sector
        recorded.append(apply(launches * mask[:, None], ab))
    close(sum(power(branch) for branch in recorded), 1)
    close(sum(escape(terminal, branch) for branch in recorded), 0)

    coherent = []
    for reference_phase in (1, 1j):
        arms = [
            (ordinary + sign * reference_phase * reversed_blocks) / 2
            for sign in (1, -1)
        ]
        close(sum(power(arm) for arm in arms), 1)
        coherent.extend(arms)
    for arm in [ordinary, reversed_blocks, *coherent, *recorded]:
        charge, charge_and_flux = charge_flux(arm)
        close(charge, 0)
        close(charge_and_flux, 0)
        close(power(arm[GAUSS_MISMATCH]), 0)

    # The same supplied phase plate gives no order signal with any posted word.
    ordinary_dark = (apply(phase(launches), ab) - phase(ordinary)) / 2
    close(power(ordinary_dark), 0)
    # The swap of live specimens is a separate intervention, unlike an
    # exchange comparison on expendable copies for posting the setting.
    bare = apply(
        launches.reshape((*SHAPE, 4)).swapaxes(0, 1).reshape(launches.shape), ab
    )
    dressed = apply(fractional(launches, perm, pi / 2), ab)
    close(charge_flux(bare), [[1, 1], [0, 0]])
    close(charge_flux(dressed), 1)
    close(arm_read(bare)["Gauss_mismatch"], 1)
    close(arm_read(dressed)["Gauss_mismatch"], 0)
    close(escape(terminal, bare), 1)
    close(escape(terminal, dressed), 0)
    moved_tag = abs(terminal.conj().T @ dressed[:, :2]) ** 2
    close(moved_tag, [[0, 1], [1, 0]])
    y_output = apply(fractional(y_code, perm, pi / 2), ab)
    close(arm_read(y_output)["opposite_address_charge_and_compensated_flux"], 1)
    close(abs(terminal.conj().T @ y_output) ** 2, 0)
    blank_output = apply(fractional(blank, perm, pi / 2), ab)
    close(power(blank_output[(RIGHT_LOAD == 1) | (LOAD_LEFT == 1)]), 0)

    first = apply(fractional(phase(launches), perm, pi / 2), ab)
    second = apply(phase(fractional(launches, perm, pi / 2)), ab)
    supplied_dark = (first - second) / 2
    close([power(supplied_dark), escape(terminal, supplied_dark)], [[1] * 4, [0] * 4])
    return {
        "retained_charge_sector_port": first_port,
        "recorded_native_by_charge_sector": [arm_read(arm) for arm in recorded],
        "native_fixed_archive_order": arm_read(ordinary),
        "coherent_native_order_arms": [
            {**arm_read(arm), "outside_transported_code": escape(terminal, arm)}
            for arm in coherent
        ],
        "native_word_with_link_plate_dark": power(ordinary_dark),
        "bare_swap_control": arm_read(bare),
        "dressed_swap_control": arm_read(dressed),
        "dressed_X_tag_by_terminal_and_launch": moved_tag,
        "orthogonal_Y_with_X_tag": power(terminal.conj().T @ y_output),
        "blank_mark_probability": power(
            blank_output[(RIGHT_LOAD == 1) | (LOAD_LEFT == 1)]
        ),
        "dressed_swap_with_link_plate_dark": power(supplied_dark),
    }


def counted_panels(rows):
    offered = []
    rates = []
    for row in rows:
        reads = row["reads"]
        dark = reads["coherent_native_order_arms"][1]
        for name, probabilities in (
            ("native_order_dark", dark["offered_probability"]),
            ("native_dark_outside_code", dark["outside_transported_code"]),
            (
                "native_dark_charge_and_flux",
                dark["opposite_address_charge_and_compensated_flux"],
            ),
            (
                "bare_swap_Gauss_mismatch",
                reads["bare_swap_control"]["Gauss_mismatch"][:2],
            ),
            (
                "dressed_swap_charge_and_flux",
                reads["dressed_swap_control"][
                    "opposite_address_charge_and_compensated_flux"
                ],
            ),
            ("dressed_order_dark", reads["dressed_swap_with_link_plate_dark"]),
        ):
            offered.extend(
                (row["sweep"], name, launch)
                for launch in READER_TAGS[: len(probabilities)]
            )
            rates.extend(probabilities)
    probabilities = np.clip(rates, 0, 1)
    starts = 2**20
    seeds = (6396870, 7961447)
    banks = np.stack(
        [np.random.default_rng(seed).binomial(starts, probabilities) for seed in seeds]
    )
    radius = sqrt(log(2 * banks.size / 0.01) / (2 * starts))
    assert np.max(abs(banks / starts - probabilities)) < radius
    escapes = [
        i
        for i, (_, name, _) in enumerate(offered)
        if name == "native_dark_outside_code"
    ]
    assert np.min(banks[:, escapes] / starts) > radius
    return {
        "offered_labels": offered,
        "starts_per_offer_and_bank": starts,
        "seeds": seeds,
        "counts": banks.tolist(),
        "simultaneous_99_probability_radius": radius,
    }


def run():
    words, capture = booked_words()
    frame, host, _, record = booking()
    perm = dressed_exchange()
    assert (record["source"], record["clear_receiver"]) == PORTS
    x, y = frame[:, 0], frame[:, 1]
    calibration = charge_readout(x)
    assert calibration["source_minus_clear_reference_coulomb_units"] == 1
    clear = tag(host, False)
    code = prepare(tag(x, True), clear, perm)
    y_code = prepare(tag(y, True), clear, perm)
    blank = prepare(clear, clear, perm)[:, :1]
    close(code.conj().T @ code, np.eye(2))
    close(power(RIGHT_LOAD[:, None] * code), [0, 1])
    rows = [
        {
            "sweep": day,
            "booked_ports_and_sign_bytes": [
                (ports, f"{byte:02x}") for ports, byte in word
            ],
            "reads": panel(word, code, y_code, blank, perm),
        }
        for day, word in words
    ]
    return clean(
        {
            "enrolment": record,
            "archive_replay": capture,
            "Coulomb_source_unit": calibration,
            "launches": READER_TAGS,
            "panels": rows,
            "simulated_banks": counted_panels(rows),
        }
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = run()
    if args.write:
        RECEIPT.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    else:
        verify(json.loads(RECEIPT.read_bytes()), receipt)
    print(
        "Verified charge, compensated flux and weak order on three posted service words."
    )
