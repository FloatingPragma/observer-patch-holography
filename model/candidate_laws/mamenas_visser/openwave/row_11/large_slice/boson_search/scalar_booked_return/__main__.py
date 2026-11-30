"""Compare a four-edge circulation correction made at the actual held appointments."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..charged_address_doublet.__main__ import clean, close
from ..collective_scalar_clock.__main__ import ensemble
from ..posted_charge_memory.__main__ import PORTS
from ..scalar_return_circulation.__main__ import scalar_records
from ..vertex_or_transient.__main__ import verify
from ..weak_scalar_record.__main__ import X, Y
from ...lepton_search.direct_x_arrival import booking, work
from ...lepton_search.electron_spin_charge import charge_readout


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "receipt.json"
EARLY, LATE, HELD = 996, 998, 1000
SEAMS = tuple(work.lab.law.LABELLING)
PANEL = "scalar_return_circulation"
SHOTS = 2**20
SEEDS = (145963, 145967)
RADIUS = sqrt(log(2 * len(SEEDS) * 4 * 2 * 5 * 3 / .01) / (2 * SHOTS))


def archive_booking():
    lab = work.lab
    owners, words, _, digest = work.enrolled()
    cap = json.loads(lab.RECEIPT.read_bytes())["capture"]
    known = json.loads((HERE.parent / PANEL / "receipt.json").read_bytes())["archive"]
    assert digest == known["capture_sha256"] and int(words[0]) == 1 << PORTS[0]
    sectors = (words[:, None] >> np.arange(12)) & 1
    operators = np.array([[lab.sim.rotation(*seam, n) for n in range(9)]
                          for seam in (*SEAMS, lab.PORTS)])
    close(operators[..., :3, 3:], 0)
    close(operators[..., 3:, :3], 0)
    close(operators.imag, 0)
    turns = operators.real
    stocks = np.broadcast_to([1., 0., 0.], (2, 12, 3)).copy()
    checksum = sha256()
    calendar = []
    totals = [0, 0]
    for day in range(1, HELD+1):
        banks = np.zeros((2, 31), dtype=np.uint8)
        order = range(30) if day % 2 else reversed(range(30))
        for appointment, index in enumerate(order, 1):
            a, b = SEAMS[index]
            same = sectors[:, a] == sectors[:, b]
            overlap = np.sum(stocks[:, a]*stocks[:, b], axis=1)
            negatives = lab.DRAW(day-1, lab.sim.INTERNAL, index, owners, 8) < ((1-same*overlap**2)/2)[:, None]
            banks[:, index] = np.packbits(negatives, axis=1, bitorder="little")[:, 0]
            for owner, n in enumerate(negatives.sum(axis=1)):
                for port in (a, b):
                    code = 3*sectors[owner, port]
                    stocks[owner, port] = turns[index, n, code:code+3, code:code+3] @ stocks[owner, port]
            if day >= EARLY:
                calendar.append((day, appointment, (a, b), int(banks[0, index])))
        a, b = lab.PORTS
        overlap = np.dot(stocks[0, a], stocks[1, b])
        negatives = lab.DRAW(day-1, lab.sim.EXTERNAL, 1, (owners[0],), 8)[0] < (1-overlap**2)/2
        banks[:, 30] = np.packbits(negatives, bitorder="little")[0]
        for owner, port in enumerate((a, b)):
            code = 3*sectors[owner, port]
            stocks[owner, port] = turns[30, negatives.sum(), code:code+3, code:code+3] @ stocks[owner, port]
        if day >= EARLY:
            calendar.append((day, 31, (a,), int(banks[0, 30])))
        uniforms = lab.DRAW(day-1, lab.sim.READER, 0, owners, 24).reshape(2, 2, 12)
        compared = ((uniforms < (1-stocks[:, None, :, 0]**2)) @ (1 << np.arange(12))).astype("<u2")
        if f"sign{day}" in cap:
            expected = np.frombuffer(bytes.fromhex(cap[f"sign{day}"]), "u1").reshape(2, 33)
            np.testing.assert_array_equal(banks, expected[:, [*range(30), 31]])
            totals[0] += banks.size*8
        if f"click{day}" in cap:
            np.testing.assert_array_equal(compared, np.frombuffer(bytes.fromhex(cap[f"click{day}"]), "<u2").reshape(2, 2))
            totals[1] += compared.size*12
        checksum.update(banks.tobytes()+compared.tobytes())
    assert checksum.hexdigest() == known["ordinary_history_sha256"]
    assert totals == known["archive_sign_and_terminal_bits_verified"]
    return calendar, known


def neighbours(port):
    return sorted(b if a == port else a for a, b in SEAMS if port in (a, b))


def edge(port, other):
    return tuple(sorted((port, other)))


def detours():
    left, right = PORTS
    return [(left, a, b, right) for a in neighbours(left) if a != right
            for b in neighbours(a) if b not in PORTS and right in neighbours(b)]


def follow(calendar, addresses):
    chosen = []
    visits = iter(calendar)
    for a, b in zip(addresses[:-1], addresses[1:], strict=True):
        found = next((job for job in visits if job[2] == edge(a, b)), None)
        if found is None:
            return None
        chosen.append(found)
    return chosen


def step(state, appointment, edges, reference):
    address, values = state
    pair = appointment[2]
    a, b = edges[pair]
    if address not in (a, b):
        return None
    destination = b if address == a else a
    updated = list(values)
    updated[reference.index((a, b))] += (1 if address == a else -1)
    return destination, tuple(updated)


def gauss(state, reference):
    address, field = state
    load = np.eye(12, dtype=int)[PORTS[0]].copy()
    for i, (a, b) in enumerate(reference):
        load[a] -= field[i]
        load[b] += field[i]
    np.testing.assert_array_equal(load, np.eye(12, dtype=int)[address])


def mark_frames(calendar):
    frames = np.broadcast_to(np.eye(3, dtype=complex), (12, 3, 3)).copy()
    enrolled = {}
    for day, appointment, ports, byte in calendar:
        previous = frames.copy()
        geometry = work.lab.PORTS if len(ports) == 1 else ports
        turn = work.lab.sim.rotation(*geometry, byte.bit_count())[3:, 3:]
        frames[list(ports)] = turn @ frames[list(ports)]
        enrolled[day, appointment] = (previous, frames.copy())
    return enrolled


def arrival_axes(calendar, offered, source, marks, axes):
    """Carry the X, Y and Z reference stock in each transported receiver chart."""
    previous, _ = marks[calendar[0][:2]]
    carried = previous[source] @ axes
    marked = source
    pending = set(offered)
    for job in calendar:
        previous, current = marks[job[:2]]
        carried = current[marked] @ previous[marked].conj().T @ carried
        if job in pending:
            peer, = (p for p in job[2] if p != marked)
            carried = current[peer] @ current[marked].conj().T @ carried
            marked = peer
    return marked, axes.conj().T @ current[marked].conj().T @ carried


def search(calendar, initial, target, reference):
    """Keep all reachable complete link words, including arbitrarily repeated traversals."""
    choices = {edge(*pair): pair for pair in reference}
    paths = {initial: []}
    for job in calendar:
        if job[2] not in choices:
            continue
        for start, visits in tuple(paths.items()):
            after = step(start, job, choices, reference)
            if after is None:
                continue
            gauss(after, reference)
            if after not in paths or len(paths[after]) > 1+len(visits):
                paths[after] = [*visits, job]
        if target in paths:
            return paths[target], len(paths)
    return None, len(paths)


def route_receipt(calendar, forward, right, start, frames, axes):
    reference = [PORTS, *zip(forward[:-1], forward[1:], strict=True)]
    direction = 1-2*right
    path = forward[::-1] if right else forward
    active = [item for item in calendar if item[0] >= start]
    offered = follow(active, path)
    assert offered is not None
    initial = (path[0], (right, 0, 0, 0))
    target = (path[-1], (1-right, 0, 0, 0))
    alternative = (path[-1], (right, direction, direction, direction))
    choices = {edge(*pair): pair for pair in reference}
    state = initial
    for job in offered:
        state = step(state, job, choices, reference)
        gauss(state, reference)
    assert state == alternative
    later = [job for job in active if job[:2] > offered[-1][:2]]
    correction, n = search(later, alternative, target, reference)
    if start == EARLY:
        assert correction and len(correction) == 4
        assert correction == follow(later, path[::-1]+(path[-1],))
        assert correction[-1][:2] == (999, 29)
    else:
        assert correction is None
    direct = follow(active, PORTS[::-1] if right else PORTS)[0]
    assert direct[:2] < offered[-1][:2]
    assert step(initial, direct, choices, reference) == target
    gauss(target, reference)
    paths = [[direct], [*offered, *(correction or [])]]
    for planned in paths:
        destination, reads = arrival_axes(active, planned, path[0], frames, axes)
        assert destination == target[0]
        close(reads, np.eye(3))
    return {"path": path, "direction": direction, "start_from_sweep": start,
            "oriented_field_edges": reference, "initial_field": initial[1],
            "direct_appointment": direct, "detour_appointments": offered,
            "direct_field": target[1], "field_before_correction": alternative[1],
            "return_appointments": correction, "reachable_complete_field_words": n}


def comparisons(returned, scalar, rngs):
    direct, detour = returned["direct_field"], returned["field_before_correction"]
    right = int(returned["direction"] < 0)
    # Sum probabilities of spectator outcomes, keeping the flag and X tag.
    p = abs(scalar)**2
    reference = np.stack((p[0].sum(axis=0), p[1:].sum(axis=(0, 1))), axis=-1)
    settle = returned["return_appointments"] is not None
    end = direct if settle else detour
    cases = [("corrected" if settle else "held_uncorrected", [(), ()])]
    if settle:
        cases.extend([("destination_copy", [(1-right,), (1-right,)]),
                      ("one_link_copy", [(direct[0],), (detour[0],)])])
    report = []
    for arm, copied in cases:
        alternatives = [(direct, copied[0]), (end, copied[1])]
        outcomes = list(dict.fromkeys(alternatives))
        laws = np.zeros((2, len(outcomes), 2, 2))
        destination_sign = 1-2*right
        for i, herald in enumerate((1, -1)):
            for j, result in enumerate(outcomes):
                a = int(alternatives[0] == result)
                b = int(alternatives[1] == result)
                laws[i, j] = ((a+herald*destination_sign*b)/2)**2 * reference
        close(laws.sum(), 1)
        wrong = laws[1-right].sum()
        close(wrong, 0 if len(outcomes) == 1 else .5)
        banks = []
        for rng in rngs:
            c = rng.multinomial(SHOTS, np.clip(laws.ravel(), 0, 1)/laws.sum()).reshape(laws.shape)
            assert abs(c[1-right].sum()/SHOTS-wrong) < RADIUS
            assert abs(c[1-right, :, 1, 0].sum()/SHOTS-laws[1-right, :, 1, 0].sum()) < RADIUS
            banks.append(c.tolist())
        report.append({"readout": arm, "field_and_copy_labels": outcomes, "wrong_herald_probability": wrong,
                       "joint_probabilities_by_herald_field_copy_flag_X": laws, "independent_banks": banks})
    return report


def run():
    calendar, archive = archive_booking()
    frame, _, _, anchor = booking()
    charge = charge_readout(frame[:, 0])
    assert charge["source_minus_clear_reference_coulomb_units"] == 1
    paths = detours()
    assert len(paths) == 4
    design = json.loads((HERE.parent / "collective_scalar_clock" / "design.json").read_bytes())
    trace, _, _, _, _, _ = ensemble(design)
    scalar, _ = scalar_records(trace, trace, (X+Y)/sqrt(2))
    frames = mark_frames(calendar)
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    hearings = [route_receipt(calendar, path, right, start, frames, frame)
                for start in (EARLY, LATE) for path in paths for right in (0, 1)]
    for returned in hearings:
        returned["simulated_scalar_herald"] = comparisons(returned, scalar, rngs)
    return clean({"archive": archive, "calibrated_booking": anchor, "charge_reference": charge,
                  "frozen_terminal_sweep": HELD, "shots_per_setting": SHOTS, "bank_seeds": SEEDS,
                  "simultaneous_99_probability_radius": RADIUS, "trials": hearings})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    else:
        verify(json.loads(RECEIPT.read_bytes()), result)
    print("Verified the four-edge returns against the frozen 10M booking schedule.")
