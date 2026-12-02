"""Source-conditioned weak tomography at the primary release of an independent probe."""
import argparse
from collections import Counter
from functools import lru_cache
from hashlib import sha256
import json

import numpy as np

from model.experiments.joined_seam.replay import LOADS, WEAK_DOWN, WEAK_UP
from ...receipts import matches
from ...row_01.regional_moments import PAULI
from ...row_02.herald import quiet_operator
from ...row_04.exact_release import verify as verify_write_and_meters
from .experiment import HERE, PANELS, body_panel, references, require

RECEIPT = HERE / "phase_probe.json"
IDENTITY = np.eye(3, dtype=np.int8)
# Right-handed quarter turns on Bloch vectors at the three labeled gateways.
QUARTER = np.array([[[1, 0, 0], [0, 0, -1], [0, 1, 0]],
                    [[0, 0, 1], [0, 1, 0], [-1, 0, 0]],
                    [[0, -1, 0], [1, 0, 0], [0, 0, 1]]], dtype=np.int8)


def service_word(panel, reverse_slots, expected):
    """Order only mutually booked services. Check both ends of all offers."""
    row = panel[0]
    require(tuple(row[:4]) == (1, 1, 1, 255), "Probe did not remain an original single")
    require(np.array_equal(row[7:22], expected[7:22]), "Changed probe calendar or ballot")
    ranks = row[8:14].copy().view("<u2")
    word = []
    for slot, back in enumerate(reverse_slots):
        other = panel[1 + slot]
        back = int(back)
        value = int(row[4 + slot])
        load, status = (value >> 2) & 3, value >> 4
        enrolled = bool(row[7] & (1 << slot) and other[7] & (1 << back))
        require(value & 3 == 1 and load <= 2 and status == (0 if enrolled else 3)
                and int(other[4 + back]) == ((status << 4) | 4 | load)
                and ranks[slot] == other[8:14].copy().view("<u2")[back]
                and bool(ranks[slot]) == enrolled, "Invalid reciprocal probe service")
        if enrolled:
            word.append((int(ranks[slot]), slot, load))
    require(len({rank for rank, _, _ in word}) == len(word), "Concurrent services at one probe")
    return tuple((slot, load) for _, slot, load in sorted(word))


def native_rotations(restoration):
    """Extract the weak channel for each sharp peer load and either native operand order."""
    operator = np.asarray(restoration, dtype=complex)
    size = len(LOADS)
    result = {}
    for peer, load in enumerate(LOADS):
        for offset, step in ((peer, size), (peer * size, 1)):
            cols = [offset + step * i for i in (WEAK_UP, WEAK_DOWN)]
            images = operator[:, cols]
            gate = images[cols]
            require(np.allclose(np.delete(images, cols, axis=0), 0)
                    and np.allclose(gate.conj().T @ gate, np.eye(2)), "Probe or peer left its sector")
            bloch = np.array([[np.trace(a @ gate @ b @ gate.conj().T).real / 2 for b in PAULI] for a in PAULI])
            integer = np.rint(bloch).astype(np.int8)
            require(np.allclose(bloch, integer, atol=1e-13, rtol=0), "Native law exceeds quarter-probability encoding")
            require(np.array_equal(result.setdefault(load, integer), integer), "Inconsistent peer or operand frame")
    return result


def compose(word, gates):
    result = IDENTITY
    for slot, load in word:
        result = gates[slot][load] @ result
    return result


@lru_cache(maxsize=256)
def rotation(word):
    return compose(word, [(gate.T, IDENTITY, gate) for gate in QUARTER])


def joint_quarters(rot):
    """P(axes i,j; signs a,b) times four, retaining the outside outcome."""
    signs = np.array([-1, 0, 1], dtype=np.int8)
    products = np.outer(signs, signs)
    return np.where(products, 1 - rot[:, :, None, None] * products, 0).astype(np.uint8)


def single_change(left, right):
    require(tuple(k for k, _ in left) == tuple(k for k, _ in right), "Changed probe bookings")
    differences = [(k, min(q, r), max(q, r))
                   for (k, q), (_, r) in zip(left, right, strict=True) if q != r]
    return differences[0] if len(differences) == 1 else None


def measure():
    verify_write_and_meters()
    native_gates = native_rotations(quiet_operator())

    @lru_cache(maxsize=256)
    def native(word):
        return compose(word, [native_gates] * 3)

    base = references()
    with np.load(PANELS, allow_pickle=False) as archive:
        rows = archive["rows"]
    n = len(base["neighbors"])
    require(rows.shape == (n, n-1, 2, 3, 4, 48) and rows.dtype == np.uint8, "Unexpected panel format")
    witnesses = [Counter(), Counter()]
    examples = [{}, {}]
    control_tv = Counter()
    changed_by_lag = Counter()
    stream = sha256()
    native_stream = sha256()
    native_changes = 0
    for s in range(n):
        for p in range(n):
            if p == s:
                continue
            words = [service_word(body_panel(rows, s, p, source_load, 1),
                                  base["reverse"][p], base["primary_rows"][p]) for source_load in (0, 2)]
            change = single_change(*words)
            if change is not None:
                label = "%d:%d-%d" % change
                witnesses[s % 2][label] += 1
                examples[s % 2].setdefault(label, [s, p])
            left, right = map(rotation, words)
            native_left, native_right = map(native, words)
            native_changes += int(not np.array_equal(native_left, native_right))
            # Each nonzero joint sign changes by |delta R|/4 at a fixed pair of axes.
            twice_tv = int(np.abs(left - right).max())
            control_tv[twice_tv] += 1
            if twice_tv:
                changed_by_lag[int(base["first_receipts"][p, s]) >> 4] += 1
            for rot, restored in ((left, native_left), (right, native_right)):
                stream.update(joint_quarters(rot).tobytes())
                native_stream.update(joint_quarters(restored).tobytes())
    return {
        "seed": int(base["seed"]), "source_body_pairs": n * (n - 1),
        "preparation": "supplied weak singlet between a sharp single probe and an isolated reference",
        "readout": "primary release, XYZ at probe and reference, signs minus/outside/plus",
        "probability_stream": "uint8 four times joint Born probability, source/body/source arm/axis pair/sign pair",
        "body_panels_array_sha256": sha256(rows.tobytes()).hexdigest(),
        "native_joint_quarters_sha256": native_stream.hexdigest(),
        "native_pairs_with_changed_weak_readout": native_changes,
        "gateway_quarter_turns_joint_quarters_sha256": stream.hexdigest(),
        "gateway_quarter_turns_pair_counts_at_twice_maximum_TV": dict(sorted(control_tv.items())),
        "gateway_quarter_turns_changed_pairs_by_probe_journal_lag": dict(sorted(changed_by_lag.items())),
        "single_substitution_counts_by_source_parity": [dict(sorted(c.items())) for c in witnesses],
        "first_single_substitution_source_body_by_parity": examples,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure()
    if args.verify:
        require(matches(RECEIPT, result), "Different weak-probe receipt")
    else:
        print(json.dumps(result, indent=2))
