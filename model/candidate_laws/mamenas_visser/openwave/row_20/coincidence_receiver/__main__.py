"""Compare locally readable and jointly recoverable keys at fixed ranged stations."""

import argparse
from itertools import pairwise
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation import reader, reference
from model.experiments.mamenas_visser_formation.lss202_geometry.topology import Topology
from model.experiments.mamenas_visser_formation.lss202_records import RecordArchive

from ...observer_atlas.smart_batch.records import digest, radius
from ...row_21.radar_frames.rail import BANK, decode_rails
from ...row_29.sector_reach.first_sweep import NEGATIVES, click_probabilities
from ...row_29.sector_reach.two_gateways import ordered_ports, replay_internal
from ..independent_rod import measure as survey
from ..relay_cut import __main__ as relay

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json"
STARTS = 2**16
SEEDS = (206421, 206429)
TOL = 1e-12
SETTINGS = {
    "coherent": np.pi / 2,
    "held_plate": np.pi / 6,
    "dephased": np.pi / 2,
    "local_pickup": np.pi / 2,
}


def level13_frame(folder, endpoint):
    owner, port = endpoint
    record = reader.read(folder, 13, owner)
    word = sum(bit << p for p, bit in enumerate(record["first_sectors"]))
    masks = [int(sign < 0) for sign in record["internal_AB_sign"]]

    def uniform(tag):
        return (reference.word(reference.BASE + 13, owner, tag) >> 11) / reference.SCALE

    ray = replay_internal(word, masks, 1, lambda slot: [uniform(slot + 1)])
    rates = click_probabilities(ray)
    for bank, start in (("A", 32), ("B", 48)):
        outcome = [int(uniform(start + p) < prob) for p, prob in enumerate(rates)]
        assert outcome == record[f"internal_reader_{bank}"]
    return ray[port], {
        "sector_word": word,
        "sign_words": masks,
        "reader_A": record["internal_reader_A"],
        "reader_B": record["internal_reader_B"],
    }


def level202_frames(records_path, topology_path, endpoints):
    top = Topology.load(topology_path)
    draw = sim.wide_draws(202)
    slots_by_owner = {owner: i for i, owner in enumerate(top.owners)}
    with records_path.open("rb") as stream:
        archive = RecordArchive(stream)
        assert archive.metadata["topology_digest"] == top.digest()
        assert archive.metadata["arm"] == "native"
        results = []
        for owner, port in endpoints:
            record = archive.owner_record(owner, [1])
            observation = record["history"][0]
            masks = observation["sign_banks"]
            rays = replay_internal(
                record["sector_word"],
                masks[:30],
                8,
                lambda slot: draw(0, sim.INTERNAL, slot, (owner,), 8)[0],
            )
            after = rays.copy()
            row = slots_by_owner[owner]
            for slot, address in enumerate(top.ports[row]):
                peer = top.neighbors[row, slot]
                back = top.reverse_slots[row, slot]
                gate = ordered_ports(
                    (owner, int(address)),
                    (top.owners[peer], int(top.ports[peer, back])),
                )
                after[address] = (
                    sim.rotation(*gate, NEGATIVES[masks[30 + slot]]) @ after[address]
                )
            uniforms = draw(0, sim.READER, 0, (owner,), 24).reshape(2, 12)
            registered = [observation["click_word_A"], observation["click_word_B"]]
            np.testing.assert_array_equal(
                (uniforms < click_probabilities(after)) @ (1 << np.arange(12)),
                registered,
            )
            results.append(
                (
                    rays[port],
                    {
                        "sector_word": record["sector_word"],
                        "sign_words": masks,
                        "readers": registered,
                    },
                )
            )
    return results


def isometry(ray):
    """Align line zero to the archived real detector stock and line one to its complement."""
    axis = int(np.argmax([np.linalg.norm(ray[:3]), np.linalg.norm(ray[3:])]))
    axial = ray[3 * axis : 3 * axis + 3].real.copy()
    axial /= np.linalg.norm(axial)
    transverse = np.eye(3)[np.argmin(abs(axial))] - axial[np.argmin(abs(axial))] * axial
    transverse /= np.linalg.norm(transverse)
    frame = np.zeros((6, 2))
    frame[3 * axis : 3 * axis + 3] = np.column_stack([axial, transverse])
    np.testing.assert_allclose(frame.T @ frame, np.eye(2), atol=TOL)
    return frame


def plane_projectors(frame, phase):
    vectors = (
        frame
        @ np.array([[1, 1], [np.exp(1j * phase), -np.exp(1j * phase)]])
        / np.sqrt(2)
    )
    return [np.outer(v, v.conj()) for v in vectors.T]


def table_probabilities(frames, theta, setting, population=False):
    """Measure two six-level stocks with distinct polarization analyzers."""
    results = []
    if population:
        effects = [[np.outer(v, v) for v in frame.T] for frame in frames]
    else:
        effects = [
            plane_projectors(frames[0], np.pi / 2),
            plane_projectors(frames[1], 0.0),
        ]
    for key in (0, 1):
        v0 = np.kron(frames[0][:, 0], frames[1][:, 0])
        v1 = np.kron(frames[0][:, 1], frames[1][:, 1])
        phase = np.exp(1j * (1 - 2 * key) * theta)
        wave = (v0 + phase * v1) / np.sqrt(2)
        if setting == "local_pickup":
            near = frames[0] @ np.array([1, 1j]) / np.sqrt(2)
            far = frames[1] @ (np.array([1, 1 - 2 * key]) / np.sqrt(2))
            wave = np.kron(near, far)
        density = np.outer(wave, wave.conj())
        if setting == "dephased":
            density = (np.outer(v0, v0) + np.outer(v1, v1)) / 2
        if setting != "local_pickup":
            # Check the full local Born operator for either key. Any added
            # port-local work pointer on this stock reads this same marginal.
            far_marginal = np.einsum("abad->bd", density.reshape(6, 6, 6, 6))
            np.testing.assert_allclose(
                far_marginal, frames[1] @ frames[1].T / 2, atol=TOL
            )
        probabilities = [
            np.trace(np.kron(a, b) @ density).real
            for a in effects[0]
            for b in effects[1]
        ]
        results.append(probabilities)
    result = np.maximum(np.array(results).reshape(2, 2, 2), 0)
    np.testing.assert_allclose(result.sum(axis=(1, 2)), 1, atol=TOL)
    if setting != "local_pickup":
        np.testing.assert_allclose(result.sum(axis=1), 0.5, atol=TOL)
        np.testing.assert_allclose(result.sum(axis=2), 0.5, atol=TOL)
    contrast = (
        (0 if setting == "local_pickup" else 1)
        if population
        else (0 if setting == "dephased" else np.sin(theta))
    )
    for key, plane in enumerate(result):
        expected = (1 + contrast * (1 if population else 1 - 2 * key)) / 2
        np.testing.assert_allclose(np.trace(plane), expected, atol=TOL)
    return result


def paired_bank(rng, probabilities):
    keys = rng.integers(0, 2, STARTS)
    cdf = np.cumsum(probabilities.reshape(2, 4), axis=1)
    outcomes = np.sum(rng.random(STARTS)[:, None] >= cdf[keys, :3], axis=1)
    local, far = outcomes // 2, outcomes % 2
    raw = np.bincount(4 * keys + outcomes, minlength=8).reshape(2, 2, 2)
    expected = probabilities * np.bincount(keys, minlength=2)[:, None, None]
    assert np.max(abs(raw - expected)) / STARTS < radius(STARTS)
    return (keys, local, far), raw.tolist()


def reads(keys, response):
    return np.bincount(3 * keys + response, minlength=6).reshape(2, 3).tolist()


def send_share(raw, path, rng):
    keys, local, remote = raw
    events = []
    valid = np.ones(STARTS, dtype=bool)
    word = local.copy()
    for tick, (a, b) in enumerate(pairwise(path), start=1):
        live = np.flatnonzero(valid)
        counts = rng.binomial(BANK, 0.5, len(live))
        bit = word[live]
        share = decode_rails(
            np.where(bit == 0, counts, 0), np.where(bit == 1, counts, 0)
        )
        still = share >= 0
        word[live] = share
        valid[live] = still
        events.append(
            {
                "from": a,
                "to": b,
                "offer": tick,
                "valid": int(np.count_nonzero(still)),
                "minus_count_histogram": np.bincount(
                    counts, minlength=BANK + 1
                ).tolist(),
            }
        )
    np.testing.assert_array_equal(word[valid], local[valid])
    blind = reads(keys, np.full(STARTS, 2))
    merged = reads(keys, np.where(valid, word ^ remote, 2))
    for key in (0, 1):
        assert sum(merged[key][:2]) > 0
        assert merged[key][key] == sum(merged[key][:2])
    return {
        "arrival_offer": len(path) - 1,
        "read_before_share": blind,
        "read_after_share": merged,
        "offers": events,
    }


def charge_anchor(prior):
    evidence = json.loads(prior.read_text())
    work = evidence["original_source_work"]
    assert work["stations"][0][0]["port"] == 27
    return {
        "source_port": 0,
        "receiver_port": 27,
        "archived_work": work["stations"][0][0]["work"],
        "sha256": digest(prior),
    }


def acquire(usb, pilot, topology, center):
    prior = relay.RECEIPT
    old = json.loads(prior.read_text())
    archived = survey.HERE / "records.json"
    assert old["survey_sha256"] == digest(archived)
    # Authenticate physical seams and source frames again without drawing the old banks.
    _, hashed13 = survey.level13(usb)
    _, _, hashed202 = survey.level202(pilot, topology, center)
    assert hashed13 == old["level13"] and hashed202 == old["level202"]
    result = {}
    for level, panel in old["panels"].items():
        paths = {
            name: [tuple(site) for site in panel["paths"][name]]
            for name in ("open", "diverted")
        }
        verified = relay.authentication(paths, usb, pilot, topology, int(level))
        known = {
            json.dumps(entry, sort_keys=True)
            for entry in panel["archived_shared_bookings"]
        }
        assert all(json.dumps(row, sort_keys=True) in known for row in verified)
        enrollment = [panel["home"], panel["held_receiver"]]
        if level == "13":
            stocks = [level13_frame(usb, endpoint) for endpoint in enrollment]
        elif level == "202":
            stocks = level202_frames(pilot, topology, enrollment)
        else:
            stocks = [(reference.X, None)] * 2
        stations = []
        for seed in SEEDS:
            rng = np.random.default_rng(np.random.SeedSequence([seed, int(level)]))
            directions = {}
            for label, indices in (("outbound", [0, 1]), ("return", [1, 0])):
                frames = [isometry(stocks[i][0]) for i in indices]
                arms = {}
                for setting, theta in SETTINGS.items():
                    probabilities = table_probabilities(frames, theta, setting)
                    (keys, local, remote), raw = paired_bank(rng, probabilities)
                    probability_population = table_probabilities(
                        frames, theta, setting, population=True
                    )
                    _, population = paired_bank(rng, probability_population)
                    joined = reads(keys, local ^ remote)
                    stale = reads(keys, rng.integers(0, 2, STARTS) ^ remote)
                    marginal = reads(keys, remote)
                    if setting == "coherent":
                        assert all(joined[k][1 - k] == 0 for k in (0, 1))
                    if setting != "local_pickup":
                        for k in (0, 1):
                            assert abs(
                                marginal[k][k] / sum(marginal[k]) - 0.5
                            ) < radius(sum(marginal[k]))
                    else:
                        assert all(marginal[k][1 - k] == 0 for k in (0, 1))
                    for k in (0, 1):
                        assert abs(stale[k][k] / sum(stale[k]) - 0.5) < radius(
                            sum(stale[k])
                        )
                        predicted = (
                            0.5 if setting == "dephased" else (1 + np.sin(theta)) / 2
                        )
                        assert abs(joined[k][k] / sum(joined[k]) - predicted) < radius(
                            sum(joined[k])
                        )
                    menu = {}
                    if setting == "coherent":
                        for name, base_path in paths.items():
                            path = base_path if label == "outbound" else base_path[::-1]
                            rng_echo = np.random.default_rng(rng.integers(0, 2**63))
                            rng_material = np.random.default_rng(rng.integers(0, 2**63))
                            bank = send_share((keys, local, remote), path, rng)
                            bank["independent_echo"] = relay.echo(path, rng_echo)
                            bank["independent_material"] = relay.marker(
                                path, rng_material
                            )
                            assert (
                                bank["arrival_offer"]
                                == bank["independent_echo"]["half_return_offers"]
                            )
                            menu[name] = bank
                    arms[setting] = {
                        "key_near_far": raw,
                        "population_key_near_far": population,
                        "far_local_key": marginal,
                        "compared_key": joined,
                        "stale_share_key": stale,
                        "timed_readers": menu,
                    }
                directions[label] = arms
            stations.append({"seed": seed, "directions": directions})
        result[level] = {
            "endpoints": enrollment,
            "archive_frames": [x[1] for x in stocks],
            "authenticated_gateways": verified,
            "stations": stations,
        }
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "relay_receipt_sha256": digest(prior),
        "original_charge_anchor": charge_anchor(archived),
        "starts_per_detector_bank": STARTS,
        "key_local_far_axes": ["key", "local", "far"],
        "key_reply_axes": ["key", "reply"],
        "reply_order": ["0", "1", "erasure"],
        "panels": result,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("usb", "pilot", "topology", "center"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = acquire(args.usb, args.pilot, args.topology, args.center)
    payload = json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n"
    if args.write:
        RECEIPT.write_text(payload)
    elif RECEIPT.read_text() != payload:
        raise ValueError("Coincidence comparison differs from its receiver receipt")
    print("Replayed the locally timed and jointly compared receiver records.")


if __name__ == "__main__":
    main()
