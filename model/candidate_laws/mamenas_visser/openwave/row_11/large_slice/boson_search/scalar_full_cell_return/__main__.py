"""Find full-cell counterexamples to a single-link reading of a scalar return."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..charged_address_doublet.__main__ import clean, close
from ..collective_scalar_clock.__main__ import ensemble
from ..scalar_booked_return.__main__ import (
    EARLY, LATE, PORTS, SEAMS, archive_booking, arrival_axes, detours, follow, mark_frames, route_receipt,
)
from ..scalar_return_circulation.__main__ import scalar_records
from ..vertex_or_transient.__main__ import verify
from ..weak_scalar_record.__main__ import X, Y
from ...lepton_search.direct_x_arrival import booking
from ...lepton_search.electron_spin_charge import charge_readout


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "receipt.json"
LINK_INDEX = {link: i for i, link in enumerate(SEAMS)}
DIRECT = LINK_INDEX[PORTS]
READERS = (DIRECT, LINK_INDEX[1, 8])
LOADS = np.eye(12, dtype=int)
BOUNDARY = np.array([LOADS[b]-LOADS[a] for a, b in SEAMS]).T
SHOTS = 2**20
SEEDS = (609061, 609071)
READOUTS = ((DIRECT,), READERS, tuple(range(len(SEAMS))))
RADIUS = sqrt(log(2 * len(SEEDS) * 2 * len(READOUTS) * 5 / .01) / (2 * SHOTS))


def move(word, at, link):
    a, b = link
    i = LINK_INDEX[link]
    return a+b-at, (*word[:i], word[i]+(1 if at == a else -1), *word[i+1:])


def gauss(at, field):
    np.testing.assert_array_equal(LOADS[PORTS[0]] + BOUNDARY @ np.array(field), LOADS[at])


def reach(calendar, initial):
    """Track all complete link words after each appointment, preserving a shortest witness."""
    states = {initial: []}
    for day, visit, link, byte in calendar:
        possible = dict(states)
        for (at, word), used in states.items():
            if at in link:
                after = move(word, at, link)
                if after not in possible or len(used)+1 < len(possible[after]):
                    possible[after] = [*used, (day, visit, link, byte)]
        states = possible
    return states


def endpoint_returns(calendar, forward, right):
    path = forward[::-1] if right else forward
    first = follow([appointment for appointment in calendar if appointment[0] >= LATE], path)
    assert first and (first[-1][0] == 999)
    at = path[0]
    initial = tuple(right if i == DIRECT else 0 for i in range(len(SEAMS)))
    target = tuple(1-right if i == DIRECT else 0 for i in range(len(SEAMS)))
    field = initial
    gauss(at, field)
    for appointment in first:
        at, field = move(field, at, appointment[2])
        gauss(at, field)
    dest = path[-1]
    assert at == dest
    gauss(dest, target)
    available = [entry for entry in calendar if entry[:2] > first[-1][:2] and len(entry[2]) == 2]
    final = reach(available, (at, field))
    assert (dest, target) not in final
    addresses, fields = zip(*final, strict=True)
    np.testing.assert_array_equal(np.array(fields) @ BOUNDARY.T + LOADS[PORTS[0]], LOADS[list(addresses)])
    returned = []
    for (at, field), extra in sorted(final.items()):
        if at == dest:
            gauss(at, field)
            difference = [(SEAMS[i], value-target[i]) for i, value in enumerate(field) if value != target[i]]
            returned.append({"field": field, "mismatch": difference, "extra_appointments": extra})
    assert min(sum(abs(value) for _, value in item["mismatch"]) for item in returned) == 4
    digest = sha256(json.dumps(sorted(final), separators=(",", ":")).encode()).hexdigest()
    return {"detour": path, "detour_appointments": first, "direct_field": target,
            "terminal_addresses_and_field_words": len(final), "terminal_words_sha256": digest,
            "endpoint_return_words": returned}


def minimal_readers(panels):
    mismatch = [set(LINK_INDEX[edge] for edge, _ in reading["mismatch"])
                for panel in panels for reading in panel["endpoint_return_words"]]
    assert not set.intersection(*mismatch)
    pairs = [pair for pair in combinations(range(len(SEAMS)), 2)
             if all(support.intersection(pair) for support in mismatch)]
    assert len(pairs) == 5 and tuple(sorted(READERS)) in pairs and all(DIRECT in pair for pair in pairs)
    return [tuple(SEAMS[i] for i in pair) for pair in pairs]


def herald_readout(field_pair, scalar, rngs):
    """Marginalize unread links only after adding amplitudes on equal full link words."""
    references = abs(scalar)**2
    flags_and_tags = np.stack((references[0].sum(axis=0), references[1:].sum(axis=(0, 1))), axis=-1)
    outcomes = list(dict.fromkeys(field_pair))
    full_law = np.zeros((2, len(outcomes), 2, 2))
    for mode, sign in enumerate((1, -1)):
        for i, combined in enumerate(outcomes):
            a, b = (int(field == combined) for field in field_pair)
            full_law[mode, i] = ((a-sign*b)/2)**2 * flags_and_tags
    wrong = .5 if len(outcomes) == 2 else 0
    close(full_law[0].sum(), wrong)
    close(full_law[0, :, 1, 0].sum(), 1/36 if len(outcomes) == 2 else 0)
    comparisons = []
    for meters in READOUTS:
        projected = [tuple(field[i] for i in meters) for field in outcomes]
        labels = list(dict.fromkeys(projected))
        law = np.stack([full_law[:, [i for i, record in enumerate(projected) if record == label]].sum(axis=1)
                        for label in labels], axis=1)
        close(law[0].sum(), wrong)
        counts = [rng.multinomial(SHOTS, law.ravel()/law.sum()).reshape(law.shape) for rng in rngs]
        for batch in counts:
            observed_wrong = batch[0].sum()/SHOTS
            assert abs(observed_wrong-wrong) < RADIUS
            assert abs(batch[0, :, 1, 0].sum()/SHOTS-law[0, :, 1, 0].sum()) < RADIUS
        comparisons.append({"measured_links": tuple(SEAMS[i] for i in meters), "field_labels": labels,
                            "wrong_raise_herald": wrong, "counts_by_herald_field_flag_X": [c.tolist() for c in counts]})
    return comparisons


def exemplar(calendar, panels, axes, scalar, rngs):
    hidden = [(p, item) for p in panels for item in p["endpoint_return_words"]
              if item["field"][DIRECT] == p["direct_field"][DIRECT]]
    assert len(hidden) == 1
    panel, hidden_read = hidden[0]
    assert panel["detour"] == (9, 5, 1, 8)
    assert [entry[:3] for entry in hidden_read["extra_appointments"]] == [
        (999, 17, (3, 8)), (999, 18, (3, 9)), (999, 29, (8, 9)),
    ]
    support = {edge for edge, _ in hidden_read["mismatch"]}
    assert support == {(1, 5), (1, 8), (3, 8), (3, 9), (5, 9)}
    other, = (item for item in panels if item["detour"] == (8, 7, 1, 9))
    other_read, = (item for item in other["endpoint_return_words"] if not item["extra_appointments"])
    assert {edge for edge, _ in other_read["mismatch"]} == {(1, 7), (1, 9), (7, 8), (8, 9)}

    frames = mark_frames(calendar)
    active = [job for job in calendar if job[0] >= LATE]
    direct = follow(active, (9, 8))
    detour = [*panel["detour_appointments"], *hidden_read["extra_appointments"]]
    for used in (direct, detour):
        place, observed = arrival_axes(active, used, 9, frames, axes)
        assert place == 8
        close(observed, np.eye(3))
    calibration = route_receipt(calendar, (8, 1, 5, 9), 1, EARLY, frames, axes)
    assert calibration["return_appointments"][-1][:2] == (999, 29)
    target = panel["direct_field"]
    return {"detour": panel["detour"], "hidden_link_return": hidden_read,
            "matched_early_reference": calibration,
            "late_incomplete_herald": herald_readout((target, hidden_read["field"]), scalar, rngs),
            "early_matched_herald": herald_readout((target, target), scalar, rngs)}


def run():
    calendar, archive = archive_booking()
    axes, _, _, anchor = booking()
    charge = charge_readout(axes[:, 0])
    assert charge["source_minus_clear_reference_coulomb_units"] == 1
    design = json.loads((HERE.parent / "collective_scalar_clock" / "design.json").read_bytes())
    trace, _, _, _, _, _ = ensemble(design)
    scalar, _ = scalar_records(trace, trace, (X+Y)/sqrt(2))
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    panels = [endpoint_returns(calendar, path, right) for path in detours() for right in (0, 1)]
    assert sum(p["terminal_addresses_and_field_words"] for p in panels) == 2839
    assert sum(len(p["endpoint_return_words"]) for p in panels) == 56
    return clean({"archive": archive, "booking": anchor, "charge_reference": charge, "field_coordinate_order": SEAMS,
                  "panels": panels, "minimum_fixed_two_link_readers": minimal_readers(panels),
                  "same_arrival_example": exemplar(calendar, panels, axes, scalar, rngs),
                  "shots_per_arm": SHOTS, "bank_seeds": SEEDS, "simultaneous_99_probability_radius": RADIUS})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    else:
        verify(json.loads(RECEIPT.read_bytes()), result)
    print("Verified the late full-cell return and the minimal link readings.")
