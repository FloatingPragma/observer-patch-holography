"""Compare switch and reset readouts on the archived aligned release."""

import argparse
from hashlib import sha256
import gzip
from itertools import product
import json
from math import pi
from pathlib import Path

import numpy as np

from ... import clock_readout
from ...observer_atlas.smart_batch.records import counts
from . import coherent_store as store
from . import long_native_work as native

RECEIPT = Path(__file__).with_name("control-reset.json.gz")
PROTOCOL = Path(__file__).with_name("CONTROL_RESET.md")
CAPACITY = 4
READY = (CAPACITY, 0, 0)
GAP = pi / 11
KICK = pi / 4
FAMILY = 2**14
SEEDS = (230701, 230719)
SHOTS = native.SHOTS
WORDS = tuple(product((0, 1), repeat=2))
RESET = ("recover", "dump")
TOL = store.TOL
ENERGY = native.energy
ORDER = np.argsort(
    [
        [
            np.ravel_multi_index(
                tuple(row[[site, *[i for i in range(3) if i != site]]] % 3), (3, 3, 3)
            )
            for row in ENERGY.SITES[ENERGY.MARK == site]
        ]
        for site in range(3)
    ],
    axis=1,
)
ADDRESS = np.array([np.flatnonzero(ENERGY.MARK == site) for site in range(3)])
ADDRESS = np.take_along_axis(ADDRESS, ORDER, axis=1)


def agree(a, b):
    np.testing.assert_allclose(a, b, atol=TOL, rtol=0)


def shuttle(word, ladder):
    """A resonant finite exchange between a ladder and the sign pointer."""
    new = list(word)
    shift = 2 * word[2] - 1
    target = word[ladder] + shift
    if 0 <= target <= CAPACITY:
        new[ladder] = target
        new[2] = 1 - word[2]
    return tuple(new)


def controller():
    domain = product(range(CAPACITY + 1), range(CAPACITY + 1), range(2))
    for rung in domain:
        for ladder in (0, 1):
            next_rung = shuttle(rung, ladder)
            assert sum(next_rung) == sum(rung)
            assert shuttle(next_rung, ladder) == rung

    records = {}
    for arm, word in product(RESET, WORDS):
        ready = READY
        visits = []
        for public in word:
            # The sign-controlled write operates on the energy ladders.
            written = shuttle(ready, 0) if public else ready
            assert written[2] == public
            # Copy into the clean zero-gap output record before resetting.
            copied = 0 ^ written[2]
            reset = shuttle(written, int(arm == "dump")) if copied else written
            assert reset[2] == 0 and sum(ready) == sum(reset)
            visits.append(
                {"before": ready, "written": written, "public": copied, "reset": reset}
            )
            ready = reset
        assert ready == (
            READY if arm == "recover" else (CAPACITY - sum(word), sum(word), 0)
        )
        records[arm, word] = visits
    return records


def release(turns, frames):
    """Keep the work ladder coherent across the resolved second comparison."""
    basis = ENERGY.restrict(ENERGY.tensor(frames))
    identity = np.eye(6)
    align = ENERGY.restrict(
        ENERGY.tensor((identity, frames[2] @ frames[1].conj().T, identity))
    )

    def spectral(operation):
        return basis.conj().T @ operation @ basis

    _, plus1, minus1, turn1 = list(ENERGY.booked_operations(turns))[0]
    _, plus2, minus2, turn2 = list(ENERGY.booked_operations(turns))[1]
    parked_turn = np.eye(len(ENERGY.SITES))
    initial = parked_turn[:, ENERGY.STARTS]
    reference, _ = store.laws(frames, turns, "shared_store")
    output = {}
    for i, j in WORDS:
        first = (plus1, turn1 @ minus1)[i]
        booked = (plus2, minus2)[j]
        changed = {store.OFFSET: spectral(first) @ initial}
        for gate in (align, booked, (parked_turn, turn2)[j], align.conj().T):
            changed = store.step(changed, spectral(gate), True)
        assert set(changed) == {store.OFFSET}
        wave = changed[store.OFFSET].T
        agree(abs(wave) ** 2, reference[i, j, None, store.OFFSET])
        output[i, j] = wave
    return np.array(list(output.values()))


def readout(amplitudes):
    """Position and signed readings share the same ordered clock labels."""
    local = amplitudes[..., ADDRESS]
    dial = store.ENERGY_LABELS[ADDRESS]
    agree(dial, np.broadcast_to(dial[0], dial.shape))
    position = abs(local) ** 2
    agree(position[:, :, 1:].sum(axis=-1), 1 / 16)
    expected_words = np.array([1, -1, 1, -1])[:, None]
    result = {"position": position}
    a, b, c = np.moveaxis(local, 2, 0)
    for phase in (-KICK, 0, KICK):
        left = b
        right = np.exp(1j * phase) * c
        rates = np.stack(
            (
                abs(a) ** 2,
                abs(left - 1j * right) ** 2 / 2,
                abs(left + 1j * right) ** 2 / 2,
            ),
            axis=2,
        )
        agree(rates.sum(axis=2), position.sum(axis=2))
        result[f"aperture_{phase:+.5f}"] = rates
        agree(rates[:, :, 1] - rates[:, :, 2], 2 * (left.conj() * right).imag)
        agree(
            (rates[:, :, 1] - rates[:, :, 2]).sum(axis=-1),
            np.broadcast_to(np.sin(phase) * expected_words / 8, local.shape[:2]),
        )
    pooled = (position[:, :, 1] + position[:, :, 2]) / 2
    result["copied_aperture"] = np.stack((position[:, :, 0], pooled, pooled), axis=2)
    assert (
        np.max(result["copied_aperture"][:, :, 1] - result["copied_aperture"][:, :, 2])
        == 0
    )
    return result


def clock(rng, phase):
    # Adjacent-rung Ramsey reference on each separate meter. A signed
    # aperture calibration uses the same two-quadrature reader.
    banks = {
        axis: {"draws": counts(rng, [(1 + v) / 2, (1 - v) / 2], SHOTS).tolist()}
        for axis, v in (("X", np.cos(phase)), ("Y", np.sin(phase)))
    }
    interval = clock_readout.angle_read(banks, FAMILY)
    assert interval[0] <= phase <= interval[1]
    return {"banks": banks, "interval": interval}


def dial_error(readings, amplitude):
    """Bound the supported dial changes using each local clock interval."""
    gaps = np.array([row["interval_99"] for row in readings]).reshape(3, 2, 2)
    labels = (ENERGY.SITES % 3)[..., None] * np.eye(2)[ENERGY.SECTORS]
    change = labels[None, :] - labels[ENERGY.STARTS, None]
    change = change[np.any(abs(amplitude) > TOL, axis=0)]
    lower = np.where(change >= 0, gaps[..., 0], gaps[..., 1])
    upper = np.where(change >= 0, gaps[..., 1], gaps[..., 0])
    lows = (lower * change).sum(axis=(1, 2))
    highs = (upper * change).sum(axis=(1, 2))
    assert np.all(lows <= TOL) and np.all(highs >= -TOL)
    return float(lows.min()), float(highs.max())


def measure(rng, laws, population, meters):
    error = clock_readout.signed_error(SHOTS, FAMILY)
    switch, reset = (meters[label]["interval"] for label in ("switch", "reset"))
    out = {}
    for arm, name in product(RESET, laws):
        rate = laws[name] * population[None, :, None, None]
        agree(rate.sum(), 1)
        # Same probability law, separately sampled for each reset. The
        # controller word joins to the same first two public signs.
        draws = counts(rng, rate, SHOTS)
        sign_counts = draws.sum(axis=(1, 2, 3))
        negative = sum(
            int(n) * sum(word) for word, n in zip(WORDS, sign_counts, strict=True)
        )
        entry = {"counts": ENERGY.deposit(draws), "negative_signs": negative}
        assert abs(negative / SHOTS - 0.75) <= error
        if name == "position":
            entry["arrivals"] = int(draws[:, :, 2].sum())
            agree(rate[:, :, 2].sum(), 0.25)
            assert abs(entry["arrivals"] / SHOTS - 0.25) <= error
            lo, hi = negative / SHOTS - error, negative / SHOTS + error
            entry["write_debit_per_start_interval"] = [lo * switch[0], hi * switch[1]]
            if arm == "dump":
                entry["reset_gain_per_start_interval"] = [lo * reset[0], hi * reset[1]]
                entry["controller_residual_per_start_interval"] = [
                    hi * min(0, reset[0] - switch[1]),
                    hi * max(0, reset[1] - switch[0]),
                ]
            else:
                entry["reset_gain_per_start_interval"] = [0, 0]
                entry["controller_residual_per_start_interval"] = [0, 0]
        else:
            contrast = draws[:, :, 1].sum(axis=(1, 2)) - draws[:, :, 2].sum(axis=(1, 2))
            expected = rate[:, :, 1].sum(axis=(1, 2)) - rate[:, :, 2].sum(axis=(1, 2))
            assert np.all(abs(contrast / SHOTS - expected) <= error)
            entry["signed_counts_by_word"] = contrast.tolist()
        out[f"{arm}/{name}"] = entry
    return out


def run(center, topology):
    excerpt = native.center_excerpt(center, topology)
    _, held = native.replay_center(excerpt)
    original = json.loads(native.RECEIPT.read_text())
    prior = json.loads(store.RECEIPT.read_text())
    assert original["center_records_sha256"] == excerpt["archive_file_sha256"]
    assert original["topology_sha256"] == excerpt["topology_source_digest"]
    assert prior["archive_file_sha256"] == excerpt["archive_file_sha256"]
    controls = controller()
    routes = []
    for route in original["selected"]:
        turns = tuple(
            native.formation.rotation(*e, native.SATURATED) for e in route["edges"]
        )
        frames = store.spectral_frames(turns)
        amplitude = release(turns, frames)
        laws = readout(amplitude)
        stations = []
        for seed in SEEDS:
            rng = np.random.default_rng([seed, *route["ports"]])
            meters = {
                label: clock(rng, GAP) for label in ("switch", "pointer", "reset")
            }
            readers = [clock(rng, phase) for phase in (-KICK, 0, KICK)]
            _, _, dials = native.clock.phase_calibration(
                (turns[0], turns[0], turns[1]), rng
            )
            for pair in dials:
                lower, upper = clock_readout.angle_read(pair["banks"], FAMILY)
                pair["interval_99"] = [-upper, -lower]
            outputs = {}
            for stop in native.STOPS:
                ref = frames[0][3:, 3:]
                stock = held[stop][route["ports"][0]]
                population = (ref.conj().T @ stock @ ref).diagonal().real
                agree(population.sum(), 1)
                banks = measure(rng, laws, population, meters)
                outputs[stop] = banks
            stations.append(
                {
                    "seed": seed,
                    "meters": meters,
                    "aperture_calibration": readers,
                    "material_calibration": dials,
                    "material_dial_change_interval": dial_error(dials, amplitude),
                    "stops": outputs,
                }
            )
        routes.append({"ports": route["ports"], "stations": stations})
    files = (
        PROTOCOL,
        Path(__file__),
        native.RECEIPT,
        store.RECEIPT,
        Path(store.__file__),
        center,
        topology,
    )
    return {
        "source_sha256": {f.name: sha256(f.read_bytes()).hexdigest() for f in files},
        "starts": SHOTS,
        "simultaneous_count_family": FAMILY,
        "work_word": store.OFFSET,
        "axes": [
            "contact_sign_word",
            "initial_mark_line",
            "readout",
            "ordered_line_triplet",
        ],
        "words": WORDS,
        "controller": [
            {"reset_arm": arm, "sign_word": word, "pointer_records": records}
            for (arm, word), records in controls.items()
        ],
        "routes": routes,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("center", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    body = (
        json.dumps(
            run(args.center, args.topology), separators=(",", ":"), allow_nan=False
        )
        + "\n"
    ).encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(body, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != body:
        raise ValueError("Control and reset replay differs from the deposited counts")
    print(
        "Verified the aligned release, switch and reset registers, and signed aperture comparison."
    )


if __name__ == "__main__":
    main()
