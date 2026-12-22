"""Audit the donor energy sign and three independent work pointers on the enrolled marked pair."""

from functools import cache
from hashlib import sha256
from itertools import product
import json
from math import comb
from pathlib import Path

import numpy as np

from ..mass_calibration_leptons.bridge_work import store_lift
from . import shared_spectators as lab


RESULT = Path(__file__).with_name("spectator-work-meter.json")
TARGETS = ((0, 8), (1, 2), (1, 6))
STARTS = 2**29
CAPTURE_FIELDS = (
    "owners",
    "words",
    "sign1",
    "click1",
    "sign2",
    "click2",
    "sign1000",
    "click1000",
    "click213",
    "click245",
)


def enrolled():
    prior = json.loads(lab.RECEIPT.read_bytes())
    census = json.loads((lab.HERE.parent / "protected-shapes.json").read_bytes())
    assert prior["uri"] == census["source"] and prior["etag"] == census["etag"]
    original = {key: bytes.fromhex(v) for key, v in prior["capture"].items()}
    digest = sha256(b"".join(original[k] for k in CAPTURE_FIELDS)).hexdigest()
    assert digest == prior["result"]["capture_sha256"]
    owners = tuple(int.from_bytes(original["owners"][i : i + 52], "big") for i in (0, 52))
    words, banks, frames = lab.first_internal(owners)
    np.testing.assert_array_equal(words, np.frombuffer(original["words"], "<u2"))
    assert words[0] == 1 << lab.PORTS[0]
    stocks = frames[:, :, :, 0]
    native = stocks.copy()
    for t in range(2):
        archived = np.frombuffer(original[f"sign{t + 1}"], "u1").reshape(2, 33)
        if t:
            native, banks = lab.second_internal(native, words, owners)
        np.testing.assert_array_equal(banks, archived[:, :30])
        p = (1 - abs(np.vdot(native[0, 8], native[1, 10])) ** 2) / 2
        signs = lab.DRAW(t, lab.sim.EXTERNAL, 1, (owners[0],), 8)[0] < p
        np.testing.assert_array_equal(
            archived[:, 31], np.full(2, np.packbits(signs, bitorder="little")[0])
        )
        native = lab.turn_gateway(native, int(signs.sum()))
        uniforms = lab.DRAW(t, lab.sim.READER, 0, owners, 24).reshape(2, 2, 12)
        bits = (uniforms < (1 - abs(native[:, :, 0]) ** 2)[:, None, :]) @ (1 << np.arange(12))
        np.testing.assert_array_equal(
            bits, np.frombuffer(original[f"click{t + 1}"], "<u2").reshape(2, 2)
        )
    return owners, words, stocks, digest


def rung_basis():
    values, basis = np.linalg.eig(lab.sim.rotation(*lab.PORTS, 1)[3:, 3:])
    order = np.argsort(np.angle(values))
    basis = basis[:, order]
    phases = np.angle(values[order])
    np.testing.assert_allclose(basis.conj().T @ basis, np.eye(3), atol=1e-13)
    np.testing.assert_allclose(phases, [-phases[-1], 0, phases[-1]], atol=1e-13)
    np.testing.assert_allclose(
        np.outer(basis[:, 0], basis[:, 0].conj()), np.outer(basis[:, 2].conj(), basis[:, 2]), atol=1e-13
    )
    return basis, phases[-1]


def prepare(stocks, basis, donor):
    prep = stocks.astype(complex)
    prep[0, 8] = basis[:, donor]
    prep[1, lab.SPECTATORS] = basis[:, 0]
    return prep


def comparison_history(owners, words, stocks, basis):
    # Retain both preparations independently. Only ordinary signed banks and
    # native binary instructions are compared between them.
    pair = np.stack([prepare(stocks, basis, k) for k in (2, 0)])
    sectors = words[:, None] >> np.arange(12) & 1
    turns = np.array(
        [[lab.sim.rotation(p, q, k).real for k in range(9)] for p, q in (*lab.law.LABELLING, lab.PORTS)]
    )
    checksum = sha256()
    comparisons = 0
    for t in range(1000):
        order = [] if t == 0 else (range(30) if t % 2 == 0 else reversed(range(30)))
        for s in order:
            p, q = lab.law.LABELLING[s]
            overlap = np.sum(pair[:, :, p].conj() * pair[:, :, q], axis=-1) * (
                sectors[:, p] == sectors[:, q]
            )
            u = lab.DRAW(t, lab.sim.INTERNAL, s, owners, 8)
            signs = u < np.clip((1 - abs(overlap) ** 2) / 2, 0, 1)[:, :, None]
            np.testing.assert_array_equal(signs[0], signs[1])
            checksum.update(np.packbits(signs[0], bitorder="little").tobytes())
            comparisons += 16
            for i in range(2):
                for port in (p, q):
                    k = 3 * sectors[i, port]
                    block = turns[s, signs[:, i].sum(axis=1), k : k + 3, k : k + 3]
                    pair[:, i, port] = (block @ pair[:, i, port, :, None])[:, :, 0]
        overlap = np.sum(pair[:, 0, 8].conj() * pair[:, 1, 10], axis=1)
        u = lab.DRAW(t, lab.sim.EXTERNAL, 1, (owners[0],), 8)[0]
        signs = u < np.clip((1 - abs(overlap) ** 2) / 2, 0, 1)[:, None]
        np.testing.assert_array_equal(signs[0], signs[1])
        checksum.update(np.packbits(signs[0], bitorder="little").tobytes())
        comparisons += 8
        block = turns[30, signs.sum(axis=1), 3:, 3:]
        for i, p in enumerate(lab.PORTS):
            pair[:, i, p] = (block @ pair[:, i, p, :, None])[:, :, 0]
        chances = np.clip(1 - abs(pair[:, :, :, 0]) ** 2, 0, 1)
        np.testing.assert_allclose(chances[0], chances[1], rtol=0, atol=1e-12)
        u = lab.DRAW(t, lab.sim.READER, 0, owners, 24).reshape(2, 2, 12)
        clicks = u < chances[:, :, None, :]
        np.testing.assert_array_equal(clicks[0], clicks[1])
        checksum.update(np.packbits(clicks[0], bitorder="little").tobytes())
    return {
        "equal_compared_booking_bits": comparisons,
        "equal_compared_reader_bits": 48000,
        "upper_and_lower_transcript_sha256": checksum.hexdigest(),
    }


def live_store_banks(owners, words, prep, donor, basis, n, park, lift):
    # Three independent five-level stores begin at level 2. Comparisons see the
    # reduced material only. No original comparison setting is forced after
    # a pointer is attached.
    states = prep.copy()
    meters = {}
    initial = (donor, 0, 0)
    for target, i in zip(TARGETS, initial, strict=True):
        v = np.zeros(15, complex)
        v[5 * i + 2] = 1
        meters[target] = v
    sectors = words[:, None] >> np.arange(12) & 1

    def density(i, p):
        if (i, p) in meters:
            v = meters[i, p].reshape(3, 5)
            return basis @ (v @ v.conj().T) @ basis.conj().T
        v = states[i, p]
        return np.outer(v, v.conj())

    def turn(i, p, pair, k):
        if (i, p) in meters:
            meters[i, p] = lift(pair, k) @ meters[i, p]
        else:
            offset = 3 * sectors[i, p]
            states[i, p] = (
                lab.sim.rotation(*pair, k)[offset : offset + 3, offset : offset + 3] @ states[i, p]
            )

    for i, p in enumerate(lab.PORTS):
        turn(i, p, lab.PORTS, 0 if park else n)
    gateway_labels = [abs(meters[key].reshape(3, 5)) ** 2 for key in TARGETS]
    banks = np.zeros((2, 30), dtype=np.uint8)
    for s in reversed(range(30)):
        p, q = lab.law.LABELLING[s]
        u = lab.DRAW(1, lab.sim.INTERNAL, s, owners, 8)
        for i in range(2):
            overlap = (
                0 if sectors[i, p] != sectors[i, q] else np.trace(density(i, p) @ density(i, q)).real
            )
            signs = u[i] < np.clip((1 - overlap) / 2, 0, 1)
            banks[i, s] = np.packbits(signs, bitorder="little")[0]
            count = int(signs.sum())
            for port in (p, q):
                turn(i, port, (p, q), count)
    labels = [abs(meters[key].reshape(3, 5)) ** 2 for key in TARGETS]
    for i, dist in zip(initial, labels, strict=True):
        mask = np.arange(3)[:, None] + np.arange(5) != i + 2
        np.testing.assert_array_equal(dist[mask], 0)
    return labels, gateway_labels, banks


def run():
    owners, words, stocks, digest = enrolled()
    basis, g = rung_basis()
    history = comparison_history(owners, words, stocks, basis)

    @cache
    def lift(pair, k):
        r = basis.conj().T @ lab.sim.rotation(*pair, k)[3:, 3:] @ basis
        return store_lift(r)

    arms = {}
    for donor_label, donor in (("upper", 2), ("lower", 0)):
        prep = prepare(stocks, basis, donor)
        p = (1 - abs(np.vdot(prep[0, 8], prep[1, 10])) ** 2) / 2
        weights = [comb(8, n) * p**n * (1 - p) ** (8 - n) for n in range(9)]
        for park in (False, True):
            endpoint = np.zeros((3, 3, 3))
            pointers = np.zeros((3, 5, 3, 5, 3, 5))
            first = np.zeros_like(pointers)
            changes = []
            for n, w in enumerate(weights):
                out, bare_banks = lab.second_internal(
                    lab.turn_gateway(prep, 0 if park else n), words, owners
                )
                bare = [abs(basis.conj().T @ out[i, k]) ** 2 for i, k in TARGETS]
                endpoint += w * np.einsum("i,j,k->ijk", *bare)
                full, checkpoint, meter_banks = live_store_banks(
                    owners, words, prep, donor, basis, n, park, lift
                )
                pointers += w * np.einsum("ia,jb,kc->iajbkc", *full)
                first += w * np.einsum("ia,jb,kc->iajbkc", *checkpoint)
                changes.append(np.count_nonzero(bare_banks != meter_banks))
            marginal = pointers.sum(axis=(1, 3, 5))
            arm = f"{donor_label}_{'parked' if park else 'active'}"
            terminal = 2 - donor
            np.testing.assert_allclose(
                first.sum(axis=(0, 1, 3, 5)), np.diag([1, 0, 0])[:, :], atol=1e-12
            )
            zero = np.array([2, 2, 2])
            pointer_bin = (terminal, 2 + donor - terminal, 1, 1, 1, 1)
            raw = pointers[pointer_bin]
            np.testing.assert_allclose(raw, marginal[terminal, 1, 1], rtol=0, atol=1e-14)
            station = []
            for seed in (631207, 631221):
                rng = np.random.default_rng(np.random.SeedSequence([seed, donor, int(park)]))
                native = rng.multinomial(STARTS, endpoint.ravel() / endpoint.sum()).reshape(3, 3, 3)
                independent = rng.multinomial(STARTS, pointers.ravel() / pointers.sum()).reshape(
                    pointers.shape
                )
                station.append(
                    {
                        "ordinary_target_events": int(native[terminal, 1, 1]),
                        "target_events_with_independent_three_store_labels": int(
                            independent[pointer_bin]
                        ),
                        "opposite_store_donor_gain_and_both_discharges": int(
                            independent[terminal, :, 1, :, 1, :].sum()
                        ),
                    }
                )
            arms[arm] = {
                "native_event_probability": float(endpoint[terminal, 1, 1]),
                "meter_event_probability": float(raw),
                "native_both_spectator_rises_probability": float(endpoint[:, 1, 1].sum()),
                "meter_both_spectator_rises_probability": float(marginal[:, 1, 1].sum()),
                "total_variation_all_27_terminal_bins": float(abs(endpoint - marginal).sum() / 2),
                "internal_bank_bytes_changed_per_first_count": list(map(int, changes)),
                "meter_levels_on_target_event": [pointer_bin[1], pointer_bin[3], pointer_bin[5]],
                "pointer_changes_on_target_event": (
                    np.array([pointer_bin[i] for i in (1, 3, 5)]) - zero
                ).tolist(),
                "probability_spectator_store_debit_at_first_gateway": float(
                    first[:, :, :, 0:2, :, :].sum() + first[:, :, :, :, :, 0:2].sum()
                ),
                "stations": station,
            }
    for park in ("active", "parked"):
        a, b = arms[f"upper_{park}"], arms[f"lower_{park}"]
        for k in (
            "native_event_probability",
            "meter_event_probability",
            "native_both_spectator_rises_probability",
        ):
            np.testing.assert_allclose(a[k], b[k], atol=1e-13, rtol=0)
    before = json.loads(lab.RECEIPT.read_bytes())["result"]["prepared_common_clock_rungs"][
        "daughter_lower_middle_upper_and_two_middle_products"
    ]
    np.testing.assert_allclose(
        arms["upper_active"]["native_event_probability"], before["active_first_gateway"][0]
    )
    np.testing.assert_allclose(
        arms["upper_parked"]["native_event_probability"], before["parked_first_gateway"][0]
    )
    return {
        "capture_sha256": digest,
        "source_and_spectators": [[6396870, 8], [6396871, 2], [6396871, 6]],
        "common_phase_gap_rad": round(float(g), 10),
        "joint_starts_per_arm_station": STARTS,
        "equal_ordinary_histories": history,
        "arms": arms,
    }


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RESULT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif json.loads(RESULT.read_bytes()) != result:
        raise ValueError("Spectator work experiment differs from the deposit")
    print(json.dumps(result, indent=2, allow_nan=False))
