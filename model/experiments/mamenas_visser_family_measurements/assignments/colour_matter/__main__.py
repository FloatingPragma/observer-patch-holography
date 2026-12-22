"""Herald a three-colour determinant with two overlapping exchange comparisons."""

import argparse
from functools import cache
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.special import betaincinv

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import reader as archive
from model.experiments.mamenas_visser_family_measurements.nucleons import measure
from model.experiments.mamenas_visser_family_measurements.quarks.mass.__main__ import (
    COUPLING,
    work_transfer,
)


HERE = Path(__file__).resolve().parent
LEVEL = 13
N = 2**23
TAG_SHOTS = 2**15
ROUNDS = 6
SEED = 39172045
# Three training counts, one held count and one terminal fidelity per arm per
# lab suffice. Overspend the denominator to cover all four paths and controls.
COMPARISONS = 300
ALPHA = 0.01 / COMPARISONS
ARMS = ("native delivered", "retained full register", "retained colour")
METER_GRID = tuple(range(4, 16))


def extract(folder):
    cfg = json.loads((folder / "protocol.json").read_text())
    rows, peers = {}, []

    def read(c):
        rows[str(c)] = {
            k: archive.row(folder, LEVEL, c, k, size).hex()
            for k, size in (("gates", 3), ("internal", 9))
        }

    read(0)
    for j in range(3):
        c, back = archive.peer(cfg, LEVEL, 0, j)
        if archive.peer(cfg, LEVEL, c, back) != (0, j):
            raise ValueError("Disconnected archive addresses")
        read(c)
        peers.append([c, back])
    return {"level": LEVEL, "root": 0, "peers": peers, "rows_hex": rows}


def ports(row, *, pinch=False):
    r = bytes.fromhex(row["internal"])
    word = int.from_bytes(r[:2], "little")
    bits = [word >> p & 1 for p in range(12)]
    signs = int.from_bytes(r[2:6], "little")
    vectors = np.tile([1.0, 0.0, 0.0], (12, 1))
    for i, edge in enumerate(law.LABELLING):
        if signs >> i & 1:
            blocks = measure.turns(edge, not pinch)
            for p in edge:
                vectors[p] = blocks[bits[p]].real @ vectors[p]
    return bits, vectors


def paths(excerpt):
    rows = excerpt["rows_hex"]
    bits, vec = ports(rows["0"])
    choices = {}
    for j, (c, k) in enumerate(excerpt["peers"]):
        byte = bytes.fromhex(rows["0"]["gates"])[j]
        p, q = byte & 15, byte >> 4
        if bytes.fromhex(rows[str(c)]["gates"])[k] != (q | p << 4):
            raise ValueError("Nonreciprocal port labels")
        remote, rv = ports(rows[str(c)])
        for edge in law.LABELLING:
            if p not in edge:
                continue
            i = edge[1] if edge[0] == p else edge[0]
            stocks = np.array([vec[i], vec[p], rv[q]])
            word = (bits[i], bits[p], remote[q])
            score = np.linalg.det(stocks) ** 2 / 6
            n = sum(word)
            if n not in choices or score > choices[n][0]:
                choices[n] = (score, [[0, i], [0, p], [c, q]], word, stocks)
    return choices


def alternating(vector, steps):
    """Keep the same three addressed specimens on every negative outcome."""
    v = vector.copy()
    survive = [1.0]
    for step in range(steps):
        first = step % 2
        v = (v - v.swapaxes(first, first + 1)) / 2
        survive.append(float(np.vdot(v, v).real))
    return v, np.array(survive)


def bounds(count, total):
    lo = float(betaincinv(count, total - count + 1, ALPHA / 2)) if count else 0.0
    hi = (
        float(betaincinv(count + 1, total - count, 1 - ALPHA / 2))
        if count < total
        else 1.0
    )
    return [lo, hi]


def history(survive, rng):
    # The first failed sign ends the run. Terminal data include every refusal.
    event = np.maximum(0, np.r_[survive[:-1] - survive[1:], survive[-1]])
    counts = rng.multinomial(N, event / event.sum())
    return counts.tolist()


def estimate(training, held):
    # The final twelve-sign bank has separate launches from the training bank.
    n1 = sum(training[2:])
    n2 = training[-1]
    a, b = bounds(n1, N), bounds(n2, N)
    c = 16 ** (-(ROUNDS - 2))
    lo = ((16 - c) * b[0] - (1 - c) * a[1]) / 15
    hi = ((16 - c) * b[1] - (1 - c) * a[0]) / 15
    wlo, whi = max(0.0, (16 * b[0] - a[1]) / 15), min(1.0, (16 * b[1] - a[0]) / 15)
    return {
        "training_survivors_after_2_and_4": [n1, n2],
        "initial_antisymmetric_weight_interval": [wlo, whi],
        "held_success_prediction": [max(0.0, lo), min(1.0, hi)],
        "held_success_interval": bounds(held[-1], N),
        "colour_fidelity_lower_from_signs_if_qutrits": wlo
        / (wlo + 4 ** (-(2 * ROUNDS - 1)) * (1 - wlo))
        if wlo
        else 0.0,
    }


@cache
def effects(reader):
    frame = (
        np.eye(3)
        if reader == 0
        else np.diag([1, 1j, -1]) @ np.roll(np.eye(3), 1, axis=0)
    )
    bases = [frame @ b for b in measure.BASES]
    return [measure.tensor([bases[k] for k in s]) for s in measure.SETTINGS]


def colour_readout(v, accept, rng, reader):
    """Independent local settings and trial-matched colours, conditional on the original word."""
    if not 0 < accept <= 1 + 1e-12:
        raise ValueError("No accepted tagged specimens")
    v = v.ravel() / np.linalg.norm(v)
    counts = []
    for B in effects(reader):
        p = abs(B.conj().T @ v) ** 2
        p = np.round(p, 14)
        counts.append(rng.multinomial(TAG_SHOTS, p / p.sum()))
    # Independent fresh preparations until the desired preterminal heralds;
    # the terminal basis is selected after acceptance.
    need = len(counts) * TAG_SHOTS
    attempts = need + int(rng.negative_binomial(need, min(1.0, accept)))
    counts = np.array(counts)
    w = measure.tomography()
    f = float((counts * w).sum() / TAG_SHOTS)
    err = np.sqrt(np.log(2 / ALPHA) * np.sum(np.ptp(w, axis=1) ** 2) / (2 * TAG_SHOTS))
    return {
        "launched_for_terminal_tags": attempts,
        "accepted_for_tags": need,
        "counts_by_settings": counts.tolist(),
        "determinant_estimate": f,
        "determinant_interval": [max(0.0, float(f - err)), min(1.0, float(f + err))],
    }


def full_source(word, stocks):
    coordinates = [
        np.pad(v, (3 * b, 3 * (1 - b))) for b, v in zip(word, stocks, strict=True)
    ]
    return measure.tensor(coordinates).reshape((6,) * 3)


def sectors(v, word):
    entries, selected = [], None
    for w in product((0, 1), repeat=3):
        block = v[tuple(slice(3 * b, 3 * b + 3) for b in w)]
        entries.append(float(np.vdot(block, block).real))
        if w == word:
            selected = block
    return np.array(entries), selected


def arm_results(word, stocks, arm, rng, lab):
    initial = measure.tensor(stocks).reshape((3,) * 3)
    if arm == "native delivered":
        return {
            "sector_word": "".join(map(str, word)),
            "terminal": colour_readout(initial, 1.0, rng, lab),
        }
    full = arm == "retained full register"
    vector = full_source(word, stocks) if full else initial
    state, survive = alternating(vector, 2 * ROUNDS)
    train = history(survive[:5], rng)
    held = history(survive, rng)
    wi = int("".join(map(str, word)), 2)
    if full:
        probabilities, terminal = sectors(state, word)
    else:
        terminal = state
        probabilities = np.zeros(8)
        probabilities[wi] = survive[-1]
    sector_counts = rng.multinomial(held[-1], probabilities / probabilities.sum())
    result = estimate(train, held)
    if full and len(set(word)) > 1:
        result.pop("colour_fidelity_lower_from_signs_if_qutrits")
    return {
        "training_refusals_and_complete": train,
        "held_refusals_and_complete": held,
        "terminal_sector_words_in_held_successes": sector_counts.tolist(),
        "original_word_given_held": bounds(int(sector_counts[wi]), held[-1]),
        "sign_inference": result,
        "terminal": colour_readout(terminal, probabilities[wi], rng, lab),
    }


def meter_reader(hits):
    intervals = [bounds(x, TAG_SHOTS) for x in hits]
    lines = [
        x
        for x, interval in zip(METER_GRID, intervals, strict=True)
        if interval[0] > 0.30
    ]
    result = {"coincident_empty_sites_and_meter_clicks": hits, "grid_lines": lines}
    if lines:
        k = METER_GRID.index(lines[0])
        lo = intervals[k][0]
        result["coincidence_interval"] = intervals[k]
        result["continuous_radius"] = float(2 * COUPLING * np.sqrt(1 / lo - 1))
    else:
        result["maximum_probability_upper"] = max(x[1] for x in intervals)
    return result


def probe_energy(initial, total, rng):
    final, _ = alternating(initial, 2 * ROUNDS)
    fidelity = float(
        abs(np.vdot(measure.DET, final.ravel())) ** 2 / np.vdot(final, final).real
    )
    measurements = {}
    shifts = {
        "native idle meter": None,
        "equal gaps": 8,
        "split gaps": 8 if total == 1 else 11,
    }
    for arm, gap in shifts.items():
        pk = [
            fidelity * work_transfer(tuning, gap) if gap is not None else 0.0
            for tuning in METER_GRID
        ]
        measurements[arm] = meter_reader(
            rng.binomial(TAG_SHOTS, np.clip(pk, 0, 1)).tolist()
        )
    # The fixed-three-port phase is invisible at every sharp word, including
    # residual nonsinglet components of the real, imperfect heralded input.
    v = initial.copy()
    for t in range(12):
        charged = np.exp(-1j * (t + 1) * 11) * v
        direct, _ = alternating(v, 2)
        shifted, _ = alternating(charged, 2)
        if not np.allclose(
            np.outer(direct, direct.conj()),
            np.outer(shifted, shifted.conj()),
            atol=2e-13,
            rtol=0,
        ):
            raise ArithmeticError("A scalar energy changed a native exchange branch")
        v = direct
    return measurements


def run(excerpt):
    labs = np.random.SeedSequence(SEED).spawn(2)
    banks = [np.random.default_rng(s) for s in labs]
    lots = {}
    for total, (score, sites, word, stocks) in sorted(paths(excerpt).items()):
        lots[str(total)] = {
            "addresses": sites,
            "sector_word": "".join(map(str, word)),
            "predicted_input_determinant_weight": float(score),
            "labs": [
                {a: arm_results(word, stocks, a, rng, n) for a in ARMS}
                for n, rng in enumerate(banks)
            ],
        }
        for n, lab in enumerate(lots[str(total)]["labs"]):
            # New preparations use separate draws from both primary lab streams.
            rng = np.random.default_rng([SEED, 107, total, n])
            entered = full_source(word, stocks)
            overlaps = [
                float(np.vdot(entered, entered.swapaxes(i, i + 1)).real) for i in (0, 1)
            ]
            success = np.cumprod([(1 - overlaps[k % 2]) / 2 for k in range(2 * ROUNDS)])
            _, kept = alternating(measure.tensor(stocks).reshape((3,) * 3), 2 * ROUNDS)
            initial = measure.tensor(stocks).reshape((3,) * 3)
            flat = [
                ports(excerpt["rows_hex"][str(c)], pinch=True)[1][p] for c, p in sites
            ]
            _, pinched = alternating(measure.tensor(flat).reshape((3,) * 3), 1)
            lab["separate_copies_control"] = {
                "fresh_full_swap_refusals_and_complete": history(
                    np.r_[1.0, success], rng
                ),
                "sham_records_from_separate_retained_comparator": colour_readout(
                    initial, kept[-1], rng, n
                ),
                "one_mark_reference_counts": rng.multinomial(
                    TAG_SHOTS, [1 / 3] * 3
                ).tolist(),
                "pinching_only_colour_first_minus_in_fixed_launches": int(
                    rng.binomial(N, pinched[1])
                ),
            }
            if total in (1, 2):
                lab["occupied_to_empty_meter"] = probe_energy(initial, total, rng)
    return {
        "schema": "oph.mv.retained_gateway_colour.v1",
        "source_excerpt": excerpt,
        "seed": SEED,
        "fixed_launches_per_training_or_held": N,
        "accepted_per_colour_setting": TAG_SHOTS,
        "ordered_colour_settings": measure.SETTINGS,
        "sector_order": ["".join(map(str, x)) for x in product((0, 1), repeat=3)],
        "alternating_rounds": ROUNDS,
        "meter_grid_in_unit_spacings": METER_GRID,
        "meter_inputs_after_decoding": {
            "equal gaps": [8, 8],
            "split gaps": [8, 11],
            "order": ["100", "011"],
        },
        "simultaneous_confidence": 0.99,
        "comparison_budget": COMPARISONS,
        "lots": lots,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path)
    modes = p.add_mutually_exclusive_group()
    modes.add_argument("--check", action="store_true")
    modes.add_argument("--record", action="store_true")
    args = p.parse_args()
    path = HERE / "results.json"
    excerpt = (
        extract(args.archive)
        if args.archive
        else json.loads(path.read_text())["source_excerpt"]
    )
    data = json.dumps(run(excerpt), separators=(",", ":"), allow_nan=False) + "\n"
    if args.check:
        if data != path.read_text():
            raise SystemExit("Gateway formation records differ")
        print("Gateway formation records reproduced.")
    elif args.record:
        path.write_text(data)
    else:
        print(data, end="")


if __name__ == "__main__":
    main()
