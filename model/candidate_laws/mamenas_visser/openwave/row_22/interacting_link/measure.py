"""Read the arriving correlation and a cold work receiver on the same starts."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..collective_link import measure as route

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json.gz"
SHOTS = 2**43
SEEDS = (328331, 328357)
LINK_SEAM = (2, 11)
METER_SEAM = (2, 3)
SIGNS = (1, -1)
ARMS = ("occupied", "link_copied", "gateway_parked", "face_copied")
I3 = np.eye(3)
WORK = np.diag([0, 1, 2])
check = route.check
face = route.face
reset = route.reset


def booking(wave, pair, sign, turn):
    """The retained native sign followed by the booked local turn on both ends."""
    return face.turn((wave + sign * wave.swapaxes(*pair)) / 2, pair, turn)


def register_in_clock(edge, setting, clock):
    """Verify the physical six-level booking restricts to the meter's three levels."""
    identity = np.eye(36).reshape(6, 6, 36)
    marked = np.array([6 * i + j for i, j in product(range(3, 6), repeat=2)])
    root = identity[:, :, marked]
    exchange = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    spectrum = np.kron(WORK, I3) + np.kron(I3, WORK)
    coordinate = np.kron(clock, clock)
    rotations = {}
    for sign in SIGNS:
        physical = face.sim.rotation(*edge, setting if sign < 0 else 0)
        booked = booking(root, (0, 1), sign, physical).reshape(36, 9)
        check(np.delete(booked, marked, axis=0), 0)
        turn = clock.conj().T @ physical[3:, 3:] @ clock
        check(turn, np.diag(turn.diagonal()))
        effect = np.kron(turn, turn) @ (np.eye(9) + sign * exchange) / 2
        check(coordinate.conj().T @ booked[marked] @ coordinate, effect)
        check(effect @ spectrum, spectrum @ effect)
        rotations[sign] = turn
    return rotations


def clock_and_bookings(source, settings):
    edge, mask = source["contacts"][-1]
    rotation = face.sim.rotation(*METER_SEAM, settings[METER_SEAM])[3:, 3:]
    eigenvalues, vectors = np.linalg.eig(rotation)
    order = np.argsort(np.angle(eigenvalues))[::-1]
    dial = vectors[:, order]
    angles = np.angle(eigenvalues[order])
    gap = float(angles[0])
    assert 0 < 2 * gap < np.pi
    check(angles, [gap, 0, -gap])
    check(dial.conj().T @ dial, I3)
    gateway = register_in_clock(edge, mask.bit_count(), dial)
    # This registered gateway has a null marked rotation for either sign.
    for pulse in gateway.values():
        check(pulse, I3)
    meter = register_in_clock(METER_SEAM, settings[METER_SEAM], dial)
    link = register_in_clock(LINK_SEAM, 0, dial)
    return dial, gap, gateway, meter, link


def enrolled_link(turn):
    source = np.outer(I3[0], I3[1])
    minus = booking(source, (0, 1), -1, turn[-1])
    refusal = face.weight(booking(source, (0, 1), 1, turn[1]))
    admitted = face.weight(minus)
    check([refusal, admitted], [0.5, 0.5])
    # This is the stationary observer's calibrated change of reference.
    link_read = np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 1]])
    root = minus @ link_read.T / np.sqrt(admitted)
    check(root, np.diag([1, 1, 0]) / np.sqrt(2))
    copied = root[:, :, None] * np.eye(3)[:, None, :2]
    check(root @ root.conj().T, np.einsum("nlc,mlc->nm", copied, copied.conj()))
    return root[..., None], copied, admitted


def detector_law(incoming, receiver, link, gateway, meter, parked):
    """Keep the two new signs, work level, and all three endpoint labels."""
    fused = np.einsum("mhrb,nlc,w->mnwhrlbc", incoming, link, I3[0])
    finished = {}
    for gate_sign in (0,) if parked else SIGNS:
        acted = (
            fused if parked else booking(fused, (0, 1), gate_sign, gateway[gate_sign])
        )
        for meter_sign in SIGNS:
            read = booking(acted, (1, 2), meter_sign, meter[meter_sign])
            if not parked:
                # On this event both swaps are certified by a missing alternative.
                swap = fused.swapaxes(0, 1).swapaxes(1, 2)
                predicted = face.turn(swap, (1, 2), meter[meter_sign])
                check(read[:, :, 2], (gate_sign * meter_sign / 4) * predicted[:, :, 2])
            levels = []
            for level in range(3):
                rooted = (
                    read[:, :, level].transpose(0, 2, 4, 1, 3, 5, 6).reshape(27, -1)
                )
                probability = face.weight(rooted)
                if probability > face.TOL:
                    rho = (rooted @ rooted.conj().T) / probability
                    tags = probability * route.joint_law(rho, receiver, receiver.conj())
                else:
                    assert probability < 1e-25
                    tags = np.zeros((4, 3, 3, 3))
                levels.append(tags)
            finished[gate_sign, meter_sign] = np.stack(levels, axis=1)
    check(np.sum(list(finished.values()), axis=(0, 2, 3, 4, 5)), 1)
    return finished


def clock_calibrations(rng, gap):
    return {
        "link_reference": reset.clock(rng, gap),
        "receiver_first": reset.clock(rng, gap),
        "receiver_upper": reset.clock(rng, 2 * gap),
        "separate_sign_switch": reset.clock(rng, reset.GAP),
    }


def transfer_calibrations(rng, meter):
    """Check the separate cold receiver against prescribed donor occupations."""
    readings = []
    for level in range(3):
        source = np.outer(I3[level], I3[0])
        expected = np.zeros((2, 3, 3))
        if level == 0:
            expected[0, 0, 0] = 1
        else:
            expected[:, level, 0] = expected[:, 0, level] = 1 / 4
        actual = np.array(
            [abs(booking(source, (0, 1), sign, meter[sign])) ** 2 for sign in SIGNS]
        )
        check(actual, expected)
        readings.append(counts(rng, actual, 2**28).tolist())
    return readings


def trace_value(law, partner):
    n = float(law[0].sum())
    return (sum(route.hits(cube, partner) for cube in law) / n - 1) / 3


def gateway_laws(source, frames, sources, dial, gateway, meter, roots):
    planned = route.verify_contacts(source["contacts"])
    results = {}
    for word in route.SIGNS:
        carried = frames[0]
        for sign, move in zip(word, planned, strict=True):
            carried = move[sign][0] @ carried
        receiver = dial.conj().T @ carried
        choices = {}
        for arm in ARMS:
            wave, _ = sources["copied_addresses" if arm == "face_copied" else "formed"]
            normalized = wave.reshape(3, 3, 3, -1) / np.sqrt(face.weight(wave))
            incoming = face.turn(normalized, (0,), receiver)
            choices[arm] = detector_law(
                incoming,
                receiver,
                roots[int(arm == "link_copied")],
                gateway,
                meter,
                arm == "gateway_parked",
            )
            occupied = np.array([face.weight(block) for block in incoming])
            check(np.arange(3) @ occupied, 1)
            upper_population = occupied[2]
            for law in choices[arm].values():
                upper = law[:, 2]
                if arm == "gateway_parked":
                    check(upper, 0)
                else:
                    check(upper.sum(axis=(1, 2, 3)), upper_population / 16)
                    check(
                        trace_value(upper, "link"),
                        1 / 3 if arm == "link_copied" else 2 / 3,
                    )
                    assert trace_value(upper, "home") <= 1 / 3 + face.TOL
        for signs in choices["occupied"]:
            a, b = (choices[arm][signs] for arm in ("occupied", "link_copied"))
            check(a.sum(axis=(2, 3, 4)), b.sum(axis=(2, 3, 4)))
        results[word] = choices
    return results


def station(rng, sources, ref, enrolled, laws, gap, meter):
    clocks = clock_calibrations(rng, gap)
    transfers = transfer_calibrations(rng, meter)
    # Independent level calibration at the supplied link source.
    # The link detector reports both preparation signs on original reference starts.
    reference_checks = {}
    for label in ("occupied", "link_copied"):
        scan = counts(rng, [0.5, 0.25, 0.25, 0], 2**28)
        measured = int(scan[1:].sum())
        reference_checks[label] = {
            "plus_refused_level_0_level_1_level_2": scan.tolist(),
            "upper_population_bound": radius(measured),
        }
    arms = {}
    for arm in ARMS:
        wave, faces = sources["copied_addresses" if arm == "face_copied" else "formed"]
        p_face = ref * face.weight(wave)
        p_route = p_face / 256
        stays = [
            (word, p_face / 4 ** len(word))
            for depth in range(1, 5)
            for word in product(SIGNS, repeat=depth)
        ]
        refused = (
            [(label, p) for label, p in faces]
            + [(["route_stay", word], p) for word, p in stays]
            + [
                (["link_plus_refused", word], p_route * (1 - enrolled))
                for word in route.SIGNS
            ]
        )
        columns = [
            (word, signs, law)
            for word, choices in laws.items()
            for signs, law in choices[arm].items()
        ]
        rows = []
        for basis in range(4):
            probabilities = np.concatenate(
                (
                    [p for _, p in refused],
                    *(enrolled * p_route * law[basis].ravel() for _, _, law in columns),
                )
            )
            rows.append(counts(rng, probabilities, SHOTS))
        totals = np.asarray(rows)
        boundary = len(refused)
        completed = totals[:, boundary:].reshape(4, len(columns), 3, 3, 3, 3)
        tables = []
        for j, (word, signs, law) in enumerate(columns):
            readings = completed[:, j]
            upper = readings[:, 2]
            records = {
                "route_word": word,
                "gateway_and_receiver_signs": signs,
                "route_link_and_meter_reset_rungs": (*word, -1, *signs).count(-1),
                "cold_receiver_and_endpoint_tags": readings.tolist(),
            }
            if signs[0]:
                assert min(b.sum() for b in upper) > 0
                upper_law = law[:, 2] / law[0, 2].sum()
                witness = route.reading(upper, upper_law, "link")
                if arm == "link_copied":
                    assert witness["interval"][0] <= 1 / 3 <= witness["interval"][1]
                else:
                    assert witness["interval"][0] > 1 / 3
                records["highest_work_reading"] = {
                    "link": witness,
                    "home": route.reading(upper, upper_law, "home"),
                    "work_interval": clocks["receiver_upper"]["interval"],
                }
            else:
                assert not upper.any()
            tables.append(records)
        histogram = completed.sum(axis=(0, 1, 3, 4, 5))
        total = int(histogram.sum())
        estimate = float(np.arange(3) @ histogram / total)
        width = radius(total, 2)
        mean_interval = [estimate - width, estimate + width]
        expectation = 1 / 4 if arm == "gateway_parked" else 3 / 8
        assert mean_interval[0] <= expectation <= mean_interval[1]
        arms[arm] = {
            "terminal": tables,
            "mean_work_in_rungs": mean_interval,
            "stopped": [
                [label, hits]
                for (label, _), hits in zip(
                    refused, totals[:, :boundary].T.tolist(), strict=True
                )
            ],
        }

        # Pool new signs only within the held route word.
        if arm == "gateway_parked":
            for word in route.SIGNS:
                kept = [
                    i
                    for i, (route_word, _, _) in enumerate(columns)
                    if route_word == word
                ]
                scored = completed[:, kept].sum(axis=(1, 2))
                exact = sum(columns[i][2].sum(axis=1) for i in kept)
                assert route.reading(scored, exact, "home")["interval"][0] > 1 / 3
    return {
        "clock_calibrations": clocks,
        "reference_level_calibrations": reference_checks,
        "source_level_then_sign_and_final_donor_receiver_levels": transfers,
        "arms": arms,
    }


def run():
    source, settings, frames, _, _ = route.booking_records()
    sources, ref, _ = route.face_sources(settings, frames, source["sectors"])
    dial, gap, gateway, meter, link = clock_and_bookings(source, settings)
    prepared, copied, enrolled = enrolled_link(link)
    laws = gateway_laws(
        source, frames, sources, dial, gateway, meter, (prepared, copied)
    )
    paths = (
        HERE / "DESIGN.md",
        Path(__file__),
        route.RECEIPT,
        Path(route.__file__),
        face.RECEIPT,
        route.archive.RECEIPT,
        route.archive.RUN,
        route.INPUTS,
        Path(reset.__file__),
    )
    return {
        "schema": "oph.mamenas-visser.ow22.interacting-link.v1",
        "sha256": {str(p.relative_to(HERE.parents[5])): digest(p) for p in paths},
        "archive_source": source,
        "appended_bookings": {
            "link_preparation": [LINK_SEAM, 0],
            "work_receiver": [METER_SEAM, settings[METER_SEAM]],
        },
        "axis_order": [
            "basis",
            "receiver_work_level",
            "center_tag",
            "home_tag",
            "link_tag",
        ],
        "starts": SHOTS,
        "seeds": SEEDS,
        "stations": [
            station(
                np.random.default_rng(seed), sources, ref, enrolled, laws, gap, meter
            )
            for seed in SEEDS
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    body = (json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(body, mtime=0))
    elif body != gzip.decompress(RECEIPT.read_bytes()):
        raise SystemExit("Interacting-link receipt differs")
    print(
        "Interacting link: original returns, signed occupied booking and independent cold receiver"
    )


if __name__ == "__main__":
    main()
