"""Observe a tagged code between the write and unwrite of a Level 202 quiet service."""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import (
    DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP, charged_write,
)
from ...v3.thermal_probes.work.work_probe import observed
from .core_bookings import HERE, INPUT, INPUT_SHA256, level202_rows, require
from .herald import single_pair_laws


SHOTS = 1024
SEED = 2026120231
OUTCOMES = ("lower", "outside", "upper")


def aperture(code):
    if code == WEAK_DOWN:
        return "lower"
    if code == WEAK_UP:
        return "upper"
    return "outside"


def write_matrix():
    pairs = list(product(range(len(LOADS)), repeat=2))
    columns = [charged_write(*pair) for pair in pairs]
    labels = sorted(set().union(*columns))
    write = sp.SparseMatrix(len(labels), len(pairs), {
        (labels.index(label), col): amplitude
        for col, entries in enumerate(columns) for label, amplitude in entries.items()
    })
    require(write.H * write == sp.eye(len(pairs)), "Complete write lost the blank input")
    return pairs, labels, write


def tapped_column(pairs, labels, write, facing, stock, rng):
    receiver_index = 1 - facing
    codes = [VACANT, VACANT]
    codes[facing] = stock
    home = sp.eye(len(pairs))[:, pairs.index(tuple(codes))]
    state = write * home
    require(write.H * state == home, "No-tap quiet inverse failed")
    record = []
    for i, (coin, contrast, first, second) in enumerate(labels):
        if state[i]:
            require(abs(contrast) == 1, "The coarse guard would reject this quiet branch")
            code = (first, second)[receiver_index]
            record.append({"coin": coin, "signed_contrast": contrast,
                           "location_of_tag": "receiver" if code == stock else "source",
                           "receiver_Z": aperture(code), "probability": str(abs(state[i])**2)})
    require(len(record) == 2, "Expected two written alternatives")
    weights, blank, failed = [], [], []
    for outcome in OUTCOMES:
        cut = state.copy()
        for i, label in enumerate(labels):
            if aperture(label[2 + receiver_index]) != outcome:
                cut[i] = 0
        probability = (cut.H * cut)[0]
        recovered = write.H * cut
        require(recovered == probability * home, "Tapped branch has another blank input component")
        clean = (recovered.H * recovered)[0]
        weights.append(probability)
        blank.append(clean)
        failed.append(probability - clean)
    require(sum(weights) == 1 and sum(blank) == sp.Rational(1, 2), "Incorrect blank recovery")
    expected = {aperture(stock), "outside"}
    require(all(p == (sp.S.Half if o in expected else 0)
                for o, p in zip(OUTCOMES, weights, strict=True)), "Unexpected Z probabilities")
    # Orthogonal intermediate pointer records decohere the two written branches.
    # W is only a blank-column isometry: its adjoint fixes the clean-return
    # probabilities, but leaves the physical outcome of a nonblank return open.
    outcomes = np.array([float(p) for arm in zip(blank, failed, strict=True) for p in arm])
    counts = rng.multinomial(SHOTS, outcomes).reshape(len(OUTCOMES), 2)
    return {
        "coin_branches": record,
        "original_position_before_and_after_untapped_quiet_return": "source",
        "untapped_blank_recovery": "1",
        "receiver_Z_at_write": dict(zip(OUTCOMES, map(str, weights))),
        "joint_tap_and_clean_recovery": dict(zip(OUTCOMES, map(str, blank))),
        "receiver_Z_and_return_counts_clean_then_failed": dict(zip(OUTCOMES, counts.tolist())),
    }


def read(material):
    require(sha256(INPUT.read_bytes()).hexdigest() == INPUT_SHA256, "Run receipt differs")
    core_path = HERE / "core-bookings.json"
    core = json.loads(core_path.read_text())
    require(core["run_receipt_sha256"] == INPUT_SHA256, "Population belongs to a different run")
    native = level202_rows(material, json.loads(INPUT.read_text()))

    def local(site):
        return native(np.uint64(site))

    history = observed(local)
    pair = core["selected_pairs"][0]
    owner, herald = pair["endpoints"]
    contacts = history(owner)[2]
    rank, partner, q, p, kind = next(e for e in contacts if e[4] == 1)
    require([q, p] == pair["formation_loads"] and rank == pair["formation_rank"] and partner == herald,
            "The selected birth differs")
    formation = [DOUBLE if load == 2 else VACANT for load in (q, p)]
    law = single_pair_laws(formation)["formed"]
    require(law[1, 0] == law[0, 1] == sp.S.Half, "Partner herald fails")
    later = [e for e in contacts if e[0] > rank]
    depth, receiver, q, p, kind = later[0]
    require((q, p, kind) == (1, 0, 0) and receiver != herald, "First later contact lacks a vacancy")
    ballot = {s: int.from_bytes(local(s)[1][14:22].tobytes(), "little") for s in (owner, receiver)}
    require(len(set(ballot.values())) == 2, "Ballot ordering is ambiguous")
    operands = sorted(ballot, key=ballot.get, reverse=True)
    facing = operands.index(owner)
    basis, labels, write = write_matrix()
    panels = {}
    for i, (condition, stock) in enumerate((("upper", WEAK_DOWN), ("lower", WEAK_UP))):
        rng = np.random.default_rng(np.random.SeedSequence([SEED, i]))
        panels[condition] = tapped_column(basis, labels, write, facing, stock, rng)

    # The next native encounter supplies a matched type of quiet control. Equal
    # sharp loads preserve the endpoint order even before unwrite, for every
    # code pair. This operator identity also preserves an entangled spectator.
    equal = next(e for e in later if e[2:5] == (1, 1, 0))
    singles = [i for i, load in enumerate(LOADS) if load == 1]
    for a, b in product(singles, repeat=2):
        require(charged_write(a, b) == {(coin, 0, a, b): sp.sqrt(2)/2 for coin in (0, 1)},
                "Equal-load control transports some of its code")
    return {"release": core["release"], "seed": core["seed"],
            "core_bookings_sha256": sha256(core_path.read_bytes()).hexdigest(),
            "input_sha256": core["input_sha256"], "native_address_offset_base": core["native_address_offset_base"],
            "candidate": owner, "original_held_partner": herald, "formation_rank": rank,
            "vacant_receiver": receiver, "service_rank": depth, "sharp_input_candidate_then_receiver": [q, p],
            "native_operands_high_ballot_then_low": operands, "ballots": {str(s): n for s, n in ballot.items()},
            "early_herald_probability": {"upper": "1/2", "lower": "1/2"},
            "tap": "On independent replicas, read a three-outcome weak Z at the vacant receiver immediately after the registered write, before unwrite. The archived primary receipt records a quiet service. The local stage meter and blank-return verification are added instruments.",
            "booked_hand": "Parked during primary staging. Dependency rank orders the service; the early and staged taps carry no independently observed elapsed time.",
            "conditional_on_held_partner_Z": panels,
            "return_interpretation": "Without the tap the coherent quiet inverse returns the entire input. With the retained which-site reading, a return test onto the blank-input image passes with probability 1/2; conditioned on passing, the code is at the original site. A failed blank return has no assigned later trajectory.",
            "equal_single_control": {"rank": equal[0], "peer": equal[1], "input_candidate_then_peer": [1, 1],
                                     "single_code_columns_checked": len(singles)**2,
                                     "candidate_signal_carried_to_peer_before_unwrite": 0},
            "fresh_samples": {"conditional_replicas_per_herald": SHOTS, "PCG64_seed": SEED},
            "inference": "The native write gives a transient one-gateway position response on this vacancy contact. These records supply no independently measured spatial impulse or kinetic energy."}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("material", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = read(args.material)
    if args.verify:
        require(result == json.loads((HERE / "staged-motion.json").read_text()), "Staged receipt differs")
        print("Verified staged locations, clean returns and the equal-load control")
    else:
        print(json.dumps(result, indent=2))
