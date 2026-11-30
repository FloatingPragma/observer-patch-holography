"""Follow the formed collective endpoint to a reciprocal level-202 gateway."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...gravity_geometry.row28_level.level202_gateway import check as geometry
from ...observer_atlas.smart_batch.records import counts, digest, radius
from ...row_02.released_energy_receiver import control_reset as reset
from ..collective_endpoint import measure as face

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json.gz"
INPUTS = geometry.HERE / "inputs.json"
SWEEP = 48
PORTS = (1, 5, 9)
FACE_WORD = (1, -1, -1)
ROUTE = (1, 0, 10, 2, 1)
SIGNS = tuple(product((1, -1), repeat=len(ROUTE) - 1))
SEEDS = (312493, 312509)
STARTS = 2**41

check = face.check
archive = face.archive


def booking_records():
    archived = json.loads(gzip.decompress(archive.RECEIPT.read_bytes()))
    run = json.loads(archive.RUN.read_bytes())
    assert digest(archive.RUN) == archived["source"]["run_sha256"]
    assert digest(Path(archive.__file__)) == archived["source"]["instrument_sha256"]
    archive.verify_excerpt(archived["excerpts"], run["archive"], archived["source"])
    previous = json.loads(gzip.decompress(face.RECEIPT.read_bytes()))
    assert digest(archive.RECEIPT) == previous["sha256"]["records.json.gz"]
    named = [
        p
        for p in previous["panels"]
        if p["sweep"] == SWEEP and p["ports"] == list(PORTS)
    ]
    assert len(named) == 1
    witness = named[0]
    cohorts = archived["excerpts"]
    center = cohorts[0]
    owner = next(o for o in cohorts if o["owner"] == witness["owner"])
    replayed = {o["owner"]: archive.replay_owner(o)[SWEEP][0] for o in cohorts}

    topology = json.loads(INPUTS.read_bytes())
    geometry.verify_inputs(topology)
    config = {
        "root_neighbor": topology["root_neighbors"],
        "root_reciprocal_slot": topology["root_reverse_slots"],
    }
    left, right = int(owner["owner"]), int(center["owner"])
    slot = next(i for i, (p, _) in enumerate(owner["gateways"]) if p == ROUTE[-2])
    other, back = face.sim.peer(config, 202, left, slot)
    assert other == right and face.sim.peer(config, 202, right, back) == (left, slot)
    gateway = owner["gateways"][slot][1]
    assert center["gateways"][back] == [ROUTE[-1], gateway]
    assert gateway == [ROUTE[-2], ROUTE[-1]]  # This source precedes the center.

    def banks(record):
        return np.frombuffer(bytes.fromhex(record["banks_hex"]), dtype="u1").reshape(
            1000, 33
        )

    owner_banks, center_banks = banks(owner), banks(center)
    np.testing.assert_array_equal(owner_banks[:, 30 + slot], center_banks[:, 30 + back])
    epoch = owner_banks[SWEEP - 1]
    edge_masks = dict(zip(archive.law.LABELLING, map(int, epoch[:30]), strict=True))
    settings = {edge: mask.bit_count() for edge, mask in edge_masks.items()}
    contacts = [
        (edge, edge_masks[edge])
        for edge in (
            tuple(sorted((p, q))) for p, q in zip(ROUTE[:-2], ROUTE[1:-1], strict=True)
        )
    ]
    contacts.append((tuple(gateway), int(epoch[30 + slot])))
    sectors = tuple((owner["sector_word"] >> p) & 1 for p in PORTS)
    assert sectors == (1, 0, 0) and list(sectors) == witness["sectors"]
    relay_tags = [(owner["sector_word"] >> p) & 1 for p in ROUTE[1:-1]]
    assert relay_tags == [1, 0, 0] and (center["sector_word"] >> ROUTE[-1]) & 1 == 0
    local, far = (replayed[o["owner"]] for o in (owner, center))
    source_trace = [
        s["sources"]["formed"]["words"][face.WORDS.index(FACE_WORD)]
        for s in witness["stations"]
    ]
    return (
        {
            "owner": owner["owner"],
            "center": center["owner"],
            "gateway_slots": [slot, back],
            "face": PORTS,
            "sweep": SWEEP,
            "sectors": sectors,
            "path": [[owner["owner"], p] for p in ROUTE[:-1]]
            + [[center["owner"], ROUTE[-1]]],
            "recorded_relay_and_receiver_sectors": [*relay_tags, 0],
            "contacts": contacts,
        },
        settings,
        local[list(PORTS)],
        far[ROUTE[-1]],
        source_trace,
    )


def copied_face(amplitude, sectors, settings):
    """Retain the receiver and every copied intermediate address record."""
    indices = face.positions(sectors)
    start = np.zeros((216, 1), complex)
    start[indices[0]] = amplitude
    histories = {(): start.reshape(6, 6, 6, 1)}
    stopped = []
    for pair, sign in zip(face.ORDERS[0], FACE_WORD, strict=True):
        next_histories = {}
        for history, wave in histories.items():
            projected = face.book(wave, PORTS, settings, pair, sign).reshape(216, 1)
            stopped.append(
                (history, "wrong_sign", face.weight(wave) - face.weight(projected))
            )
            for address, rows in enumerate(indices):
                branch = np.zeros_like(projected)
                branch[rows] = projected[rows]
                next_histories[(*history, address)] = branch.reshape(6, 6, 6, 1)
        histories = next_histories
    accepted = {}
    for history, wave in histories.items():
        if history[-1] == 0:
            accepted[history] = wave.reshape(216, 1)[indices[0]]
        else:
            stopped.append((history, "wrong_home", face.weight(wave)))
    return np.column_stack(list(accepted.values())), stopped, list(accepted)


def face_sources(settings, frames, sectors):
    start = np.kron(np.kron(frames[0, :, :1], frames[1, :, :1]), frames[2, :, :1])
    frame = np.kron(*frames[:2])
    operator = face.compile_word(PORTS, sectors, settings, face.ORDERS[0], FACE_WORD)
    formed, losses = face.follow(start, operator, 1)
    copied, copy_losses, histories = copied_face(start, sectors, settings)
    read_frame = np.kron(frame, np.eye(3))
    formed, copied = (read_frame.conj().T @ wave for wave in (formed, copied))
    reference_losses, reference = face.reference_check(1, (1, 9))
    failures = [
        ([visit], reference_losses[i])
        for i, visit in enumerate(
            ("out_wrong_sign", "out_stay", "back_wrong_sign", "back_stay")
        )
    ]

    def append(records):
        return failures + [(label, reference * weight) for label, weight in records]

    regular = append(
        [
            (["face", label], float(weight))
            for label, weight in zip(
                (
                    "wrong_sign_1",
                    "wrong_sign_2",
                    "wrong_sign_3",
                    "minority_at_H",
                    "minority_at_R",
                ),
                losses,
                strict=True,
            )
        ]
    )
    copy = append(
        [(["face_copy", label, history], loss) for history, label, loss in copy_losses]
    )
    return (
        {
            "formed": (formed, regular),
            "copied_addresses": (copied, copy),
            "tracial_vacancy": (formed, regular),
            "supplied_link_idle": (formed, regular),
            "supplied_link_exchange": (formed, regular),
        },
        reference,
        histories,
    )


def verify_contacts(contacts):
    """Verify the sharp move and stay maps for arbitrary marked/clear inputs."""
    basis = np.eye(36).reshape(6, 6, 36)
    marked_first = [p * 6 + q for p in range(3, 6) for q in range(3)]
    clear_first = [q * 6 + p for p in range(3, 6) for q in range(3)]
    maps = []
    for edge, mask in contacts:
        turns = {}
        for sign in (1, -1):
            turn = face.sim.rotation(*edge, int(mask).bit_count() if sign < 0 else 0)
            clear, marked = turn[:3, :3], turn[3:, 3:]
            check(turn[:3, 3:], 0)
            check(turn[3:, :3], 0)
            for block in (clear, marked):
                check(block.conj().T @ block, np.eye(3))
            tagged = basis[:, :, marked_first]
            transformed = face.turn(
                (tagged + sign * tagged.swapaxes(0, 1)) / 2, (0, 1), turn
            )
            transformed = transformed.reshape(36, 9)
            result = np.kron(marked, clear) / 2
            check(transformed[marked_first], result)
            check(transformed[clear_first], sign * result)
            other = np.setdiff1d(np.arange(36), [*marked_first, *clear_first])
            check(transformed[other], 0)
            turns[sign] = marked, clear
        maps.append(turns)
    return maps


def reduced_output(wave, far, turns, departure_frame, arm):
    """Build the three-observer law in analyzed frames after sharp delivery."""
    output = departure_frame
    for marked, _ in turns:
        output = marked @ output
    link_frame = turns[-1][1] @ far
    vacated = np.eye(3) / 3 if arm == "tracial_vacancy" else np.diag([1, 0, 0])
    # Put the independently prepared stock at its post-turn physical address.
    vacancy_at_link = link_frame @ vacated @ link_frame.conj().T
    wave = wave / np.sqrt(face.weight(wave))
    if arm.startswith("supplied"):
        # Start with M,H,R and an independent near,far Bell pair.
        pair = face.TRACE_CODE.reshape(3, 3)
        prepared = np.einsum("mhrk,nl->mhrnlk", wave.reshape(3, 3, 3, -1), pair)
        if arm == "supplied_link_exchange":
            prepared = prepared.swapaxes(0, 3)
        outcomes = prepared.transpose(0, 1, 4, 2, 3, 5).reshape(27, -1)
        logical = outcomes @ outcomes.conj().T
        frame = np.kron(np.kron(output, np.eye(3)), link_frame)
        return frame @ logical @ frame.conj().T, output, link_frame
    mh = wave.reshape(9, -1)
    mh_frame = np.kron(output, np.eye(3))
    physical = mh_frame @ mh
    return np.kron(physical @ physical.conj().T, vacancy_at_link), output, link_frame


def joint_law(density, receiver, link):
    laws = []
    for basis in face.colour.AXES:
        frame = np.kron(np.kron(receiver @ basis, basis.conj()), link @ basis.conj())
        law = np.diag(frame.conj().T @ density @ frame).real.reshape(3, 3, 3)
        check(law.sum(), 1)
        laws.append(law)
    return np.array(laws)


def hits(cube, partner):
    if partner == "home":
        return np.trace(cube, axis1=0, axis2=1).sum()
    return np.trace(cube, axis1=0, axis2=2).sum()


def reading(banks, laws, partner):
    n = [int(bank.sum()) for bank in banks]
    k = [int(hits(bank, partner)) for bank in banks]
    estimate = (sum(a / b for a, b in zip(k, n, strict=True)) - 1) / 3
    exact = (sum(hits(law, partner) for law in laws) - 1) / 3
    band = sum(radius(b) for b in n) / 3
    assert -face.TOL <= exact <= 1 + face.TOL
    exact = max(0.0, min(1.0, exact))
    assert abs(exact - estimate) <= band
    return {
        "value": exact,
        "interval": [max(0, estimate - band), min(1, estimate + band)],
    }


def work_word(word, mode):
    state = reset.READY
    visits = []
    for sign in word:
        public = int(sign < 0)
        written = reset.shuttle(state, 0) if public else state
        assert written[2] == public
        after = reset.shuttle(written, int(mode == "dump")) if public else written
        assert after[2] == 0 and sum(after) == sum(state)
        visits.append([state, written, public, after])
        state = after
    negative = word.count(-1)
    final = (reset.CAPACITY - negative, negative, 0) if mode == "dump" else reset.READY
    assert state == final
    return visits


def station(rng, sources, ref, laws):
    meters = {
        label: reset.clock(rng, reset.GAP) for label in ("switch", "pointer", "reset")
    }
    arms = {}
    for mode, (name, (wave, face_failures)) in product(reset.RESET, sources.items()):
        p_face = ref * face.weight(wave)
        stay = [
            (word, p_face / 4**depth)
            for depth in range(1, len(ROUTE))
            for word in product((1, -1), repeat=depth)
        ]
        failure_rates = [p for _, p in face_failures] + [p for _, p in stay]
        p_arrive = p_face / 4 ** (len(ROUTE) - 1)
        bank = []
        for basis in range(len(face.colour.AXES)):
            rates = np.concatenate(
                (
                    failure_rates,
                    *(p_arrive * laws[name][word][basis].ravel() for word in SIGNS),
                )
            )
            bank.append(counts(rng, rates, STARTS))
        boundary = len(failure_rates)
        tally = np.array(bank)
        successful = tally[:, boundary:].reshape(4, len(SIGNS), 3, 3, 3)
        arrive = []
        for i, word in enumerate(SIGNS):
            arrive.append(
                {
                    "word": word,
                    "ladder_records": work_word(word, mode),
                    "readings": successful[:, i].tolist(),
                    **{
                        partner: reading(successful[:, i], laws[name][word], partner)
                        for partner in ("home", "link")
                    },
                }
            )
        arms[f"{name}/{mode}"] = {
            "link_read": "supplied_far_end"
            if name.startswith("supplied")
            else "last_vacated_stock",
            "face_stops": [
                [label, hits.tolist()]
                for (label, _), hits in zip(
                    face_failures, tally[:, : len(face_failures)].T, strict=True
                )
            ],
            "route_stays": [
                [word, work_word(word, mode), hits.tolist()]
                for (word, _), hits in zip(
                    stay, tally[:, len(face_failures) : boundary].T, strict=True
                )
            ],
            "arrivals": arrive,
        }
    return {"clock_calibrations": meters, "arms": arms}


def run():
    source, settings, frames, far, previous = booking_records()
    sources, ref, copy_histories = face_sources(settings, frames, source["sectors"])
    turns = verify_contacts(source["contacts"])
    reset.controller()
    laws = {}
    for name, (wave, losses) in sources.items():
        check(sum(weight for _, weight in losses) + ref * face.weight(wave), 1)
        laws[name] = {}
        for word in SIGNS:
            path = [options[sign] for options, sign in zip(turns, word, strict=True)]
            law = joint_law(*reduced_output(wave, far, path, frames[0], name))
            check(law, next(iter(laws[name].values()), law))
            laws[name][word] = law
    stations = [
        station(np.random.default_rng(seed), sources, ref, laws) for seed in SEEDS
    ]
    for sample in stations:
        for name, arm in sample["arms"].items():
            for row in arm["arrivals"]:
                home, link = row["home"], row["link"]
                if name.startswith("supplied_link_exchange"):
                    check(home["value"], 1 / 9)
                    check(link["value"], 1)
                    assert link["interval"][0] > 1 / 3
                elif name.startswith("copied_addresses"):
                    assert home["interval"][1] < 1 / 3 and link["interval"][1] < 1 / 3
                else:
                    for record in previous:
                        check(home["value"], record["fusion"]["trace"]["value"])
                    assert home["interval"][0] > 1 / 3 and link["interval"][1] < 1 / 3
                    if name.startswith(("tracial_vacancy", "supplied_link_idle")):
                        check(link["value"], 1 / 9)
    inputs = (
        HERE / "DESIGN.md",
        Path(__file__),
        face.RECEIPT,
        Path(face.__file__),
        archive.RECEIPT,
        archive.RUN,
        INPUTS,
        Path(reset.__file__),
    )
    return {
        "schema": "oph.mamenas-visser.ow22.collective-link.v1",
        "sha256": {
            p.relative_to(HERE.parents[5]).as_posix(): digest(p) for p in inputs
        },
        "source": source,
        "face_word": FACE_WORD,
        "copy_arrival_histories": copy_histories,
        "starts_per_basis_and_arm": STARTS,
        "seeds": SEEDS,
        "stations": stations,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    body = (json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(body, mtime=0))
    elif body != gzip.decompress(RECEIPT.read_bytes()):
        raise SystemExit("Collective-link observer receipt differs")
    print(
        "Collective link: 16 public words, two stations, five preparations, two reset arms"
    )


if __name__ == "__main__":
    main()
