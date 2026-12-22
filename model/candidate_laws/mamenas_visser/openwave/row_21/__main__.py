"""Time a two-way comparison and a private reply with one gateway observer's spin hand."""
import math

import numpy as np
from scipy.linalg import expm
from scipy.stats import binom

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import federation
from model.experiments.mamenas_visser.__main__ import overlap_records
from ..clock_readout import run_cli
from ..row_02.acquisition import histogram
from ..row_03.measure import SMALL, angle_of

BANK = 8
TRIALS = 2**16
SPIN_SHOTS = 2**20
SEEDS = (49211, 49212)
# Covers all spin means and all all-plus upper limits across both laboratories.
SPIN_COMPARISONS = 4096
GENERATORS = law.generators(*law.port_vectors())


def gateways():
    vectors, _ = law.port_vectors()
    boards = []
    for level in range(3):
        board = federation(level)
        antipodal, adjacent = [], []
        for a, b in board.external:
            p, q = int(a % 12), int(b % 12)
            if np.array_equal(vectors[p], -vectors[q]):
                # Both conjugate and ordinary generators must cancel in the actual service.
                gamma, delta = law.seam_terms(GENERATORS[p], GENERATORS[q])
                if np.any(gamma) or np.any(delta):
                    raise ArithmeticError("nonzero antipodal generator")
                antipodal.append([int(a), int(b)])
            elif tuple(sorted((p, q))) in law.LABELLING:
                adjacent.append([int(a), int(b)])
        boards.append(dict(cells=board.cells, gateways=len(board.external),
                           antipodal=len(antipodal), adjacent=len(adjacent),
                           first_antipodal=antipodal[0], first_adjacent=adjacent[0]))
    return boards


def minus_distribution(bit, masked):
    """SWAP law of the two actual stock rays. Same-stock comparisons are always positive."""
    sender, reference = np.eye(6)[bit], np.eye(6)[0]
    p = (1 - abs(np.vdot(sender, reference)) ** 2) / 2
    if masked:
        p = (p + (1 - p)) / 2
    return binom.pmf(np.arange(BANK + 1), BANK, p)


def public_word(bit, key, masked=False):
    # Row = number of minus signs on the outward leg, column = number on the return.
    outbound = minus_distribution(bit, masked)
    return np.array([chance * minus_distribution(int(i > 0) ^ key, masked)
                     for i, chance in enumerate(outbound)])


def decode(table, bit, key):
    indices = np.arange(BANK + 1) > 0
    outward = indices[:, None]
    returned = indices[None, :]
    got_challenge = outward == bit
    got_reply = returned == (outward ^ key)
    got_key = (returned ^ bit) == key
    return {
        "both_legs": table[got_challenge & got_reply].sum(),
        "remote_challenge": table[indices == bit].sum(),
        "home_private_key": table[np.broadcast_to(got_key, table.shape)].sum(),
    }


def spin_service(labels, contrast, changed):
    left, right = [GENERATORS[p] for p in labels]
    u = law.seam_unitary(law.seam_terms(left, right), contrast)
    if changed:
        u = expm(-law.THETA * contrast * (left - right) / 2) @ u
    return law.kraus(u)


def clock_bank(ops, sector, rng):
    block = slice(3 * sector, 3 * sector + 3)
    banks = []
    for row in SMALL:
        source = np.zeros((6, 6), dtype=complex)
        source[block, block] = row[2]
        out = law.channel(ops, source)
        p = [law.probability(out[block, block], e) for e in row]
        p.append(law.probability(out, law.SECTORS[1 - sector]))
        banks.append(histogram(rng, p, SPIN_SHOTS))
    counts = np.array([b["draws"] for b in banks])
    means = (counts[:, 2] - counts[:, 0]) / SPIN_SHOTS
    err = math.sqrt(2 * math.log(2 * SPIN_COMPARISONS / 0.005) / SPIN_SHOTS)
    lower, upper = means - err, means + err
    # Simultaneous one-sided exact binomial upper limit for a bank with no missed plus.
    all_plus = counts[:, 2] == SPIN_SHOTS
    missed = -math.expm1(math.log(0.005 / SPIN_COMPARISONS) / SPIN_SHOTS)
    lower[all_plus] = np.maximum(lower[all_plus], 1 - 2 * missed)
    angles = [math.acos(np.clip((bound.sum() - 1) / 2, -1, 1)) for bound in (upper, lower)]
    ideal = angle_of(ops[sector][block, block].real)
    if not angles[0] - 1e-12 <= ideal <= angles[1] + 1e-12:
        raise ArithmeticError("spin calibration outside counting interval")
    return {"axis_counts": [b["draws"] for b in banks], "computed_angle": ideal,
            "angle_99": angles}


def individual_round_trips(rng, gateway):
    """Keep the entire tape and one home spin read on the same physical run."""
    labels = tuple(v % 12 for v in gateway)
    stocks = [np.diag(np.eye(6)[bit]) for bit in (0, 1)]
    examples = []
    for trial in range(16):
        challenge, key = rng.integers(2, size=2).tolist()
        sender = challenge
        hand = np.zeros((6, 6), complex)
        axis = trial % 3
        hand[:3, :3] = SMALL[axis, 2]
        legs = []
        for edge in (labels, labels[::-1]):
            tape = overlap_records(stocks[sender], stocks[0], rng, BANK)
            s = math.sqrt(tape["phi_estimate"])
            bit = int(s > 0)
            legs.append({"swap_plus_aa_bb_ab": [tape["swap_records"][k]["yes"] for k in ("aa", "bb", "ab")],
                         "published_s": s, "received_bit": bit})
            hand = law.channel(spin_service(edge, s, False), hand)
            sender = bit ^ key
        p = [law.probability(hand[:3, :3], effect) for effect in SMALL[axis]]
        p.append(law.probability(hand, law.SECTORS[1]))
        outcomes = histogram(rng, p, 1)["draws"]
        examples.append({"challenge": challenge, "private_key": key, "legs": legs,
                         "home_decoded_key": legs[1]["received_bit"] ^ challenge,
                         "home_spin_axis": axis, "home_terminal_spin": [-1, 0, 1, "other"][outcomes.index(1)]})
    return examples


def run():
    """Replay the gateway census, two private-bit recordings, and incremental clock readings."""
    boards = gateways()
    settings = sorted({min(4 * r / BANK, 2.0) for r in range(BANK + 1)})
    labs = []
    summary = {}
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        public = {}
        for name, masked in (("native", False), ("random_sign", True)):
            words, exact, sampled = {}, [], []
            for bit in (0, 1):
                for key in (0, 1):
                    prob = public_word(bit, key, masked)
                    bank = histogram(rng, prob, TRIALS)
                    read = decode(np.asarray(bank["draws"]) / TRIALS, bit, key)
                    predicted = decode(prob, bit, key)
                    words[f"{bit},{key}"] = {"minus_count_pairs": bank["draws"], "read": read}
                    exact.append(predicted)
                    sampled.append(read)
            mean = {k: float(np.mean([x[k] for x in exact])) for k in exact[0]}
            observed = {k: float(np.mean([x[k] for x in sampled])) for k in mean}
            radius = math.sqrt(math.log(2 * 64 / 0.01) / (2 * 4 * TRIALS))
            if any(abs(mean[k] - observed[k]) > radius for k in mean):
                raise ArithmeticError("decoded message rates miss their counting allowance")
            if (not masked and mean["both_legs"] <= 0.99) or (masked and abs(mean["home_private_key"] - 0.5) > 1e-12):
                raise ArithmeticError("two-way challenge or its changed booking law failed")
            public[name] = {"inputs_challenge_comma_private_key": words, "means": observed,
                            "simultaneous_radius": radius}
            summary[name] = mean

        clocks = {}
        for board in boards:
            for kind, changed in (("antipodal", False), ("adjacent", False), ("antipodal", True)):
                link = board[f"first_{kind}"]
                labels = tuple(v % 12 for v in link)
                tag = f"{board['cells']}_{kind}_{'difference' if changed else 'native'}"
                legs = []
                for edge in (labels, labels[::-1]):
                    rows = []
                    for phi in settings:
                        ops = spin_service(edge, math.sqrt(phi), changed)
                        reads = [clock_bank(ops, b, rng) for b in (0, 1)]
                        for record in reads:
                            if phi > 0 and ((kind == "adjacent" or changed) != (record["angle_99"][0] > 0)):
                                raise ArithmeticError("active gateway control or stationary hand failed")
                        rows.append({"squared_setting": phi, "triplets": reads})
                    legs.append(rows)
                clocks[tag] = {"gateway": link, "port_labels": labels, "out_and_back": legs,
                               "worst_two_leg_upper": sum(max(
                                   r["angle_99"][1] for row in leg for r in row["triplets"]) for leg in legs)}
        labs.append({"seed": seed, "public": public, "clocks": clocks,
                     "individual_antipodal_round_trips": individual_round_trips(rng, boards[0]["first_antipodal"])})
    summary["max_antipodal_round_trip_upper"] = max(
        read["worst_two_leg_upper"] for lab in labs for name, read in lab["clocks"].items()
        if name.endswith("antipodal_native"))
    return {"schema": "mv.openwave.21.gateway.v1", "law": law.NAME, "swap_comparisons": BANK,
            "trials_per_input": TRIALS, "shots_per_spin_axis": SPIN_SHOTS, "boards": boards,
            "spin_outcomes": ["minus", "zero", "plus", "other_sector"],
            "summary": summary, "labs": labs}


if __name__ == "__main__":
    run_cli(__file__, run)
