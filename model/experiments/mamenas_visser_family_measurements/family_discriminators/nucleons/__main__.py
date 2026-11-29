"""Two gateway colour singlets under common and resolved material charge exchange."""

import argparse
import hashlib
import json
from functools import cache
from pathlib import Path

import numpy as np
from scipy.special import betaincinv

from model.experiments.mamenas_visser_family_measurements.family_hypotheses.nucleons import (
    __main__ as release,
)

HERE = Path(__file__).resolve().parent
SHOTS = 2**26
SEEDS = (298011, 298017)
ALPHA = 0.01 / 8192
EYE = np.eye(8)
D = release.D
K = np.array([v.bit_count() for v in range(8)])
ORDER = {1: (4, 2, 1), 2: (3, 5, 6)}
SHAPES = np.array([[1, 1, 1], [2, -1, -1], [0, 1, -1]], float) / np.sqrt(
    [[3], [6], [2]]
)
PERM = np.zeros((8, 8))
PERM[0, 0] = PERM[7, 7] = 1
for n in (1, 2):
    PERM[np.ix_(ORDER[n], (3 * n - 2, 3 * n - 1, 3 * n))] = SHAPES.T
PERM_NAMES = ("000", "S1", "A1", "B1", "S2", "A2", "B2", "111")
PERM_MARKS = np.array([0, 1, 1, 1, 2, 2, 2, 3])
S = PERM[:, [0, 1, 4, 7]] @ PERM[:, [0, 1, 4, 7]].T
MIXED = EYE - S
V = EYE.copy()
a, b = PERM[:, 5], PERM[:, 6]
V -= np.outer(a - b, a - b)
RAISES = []
for bit in (4, 2, 1):
    op = np.zeros((8, 8))
    for j in range(8):
        if not j & bit:
            op[j + bit, j] = 0.5
    RAISES.append(op)
LADDER = sum(RAISES)


def root_positive(matrix):
    eig, v = np.linalg.eigh(matrix)
    if eig.min() < -1e-12:
        raise ValueError("nonpositive donor complement")
    return (v * np.sqrt(np.maximum(eig, 0))) @ v.conj().T


@cache
def instrument(name, sign):
    if name == "native uncoupled":
        trans = []
    elif name == "which site":
        trans = RAISES
    elif name == "swapped partner":
        trans = [V @ LADDER @ V.T]
    elif name == "coherent":
        trans = [LADDER]
    else:
        raise ValueError(name)
    if sign < 0:
        trans = [op.conj().T for op in trans]
    rest = root_positive(
        EYE - sum((op.conj().T @ op for op in trans), np.zeros((8, 8)))
    )
    return [(0, rest), *[(1, u) for u in trans]]


def branches(v, colour, stock, sites, visit):
    if not visit:
        return [(v, colour)]
    out = []
    for j, amplitude in enumerate(v):
        if abs(amplitude) < 1e-14:
            continue
        word = tuple(int(x) for x in f"{j:03b}")
        steps = release.challenge(stock, sites, word)
        joint, independent = release.sequence(steps)
        # Every addressed port has five internal appointments with both sharp
        # sector outcomes. Trace those orthogonal records; unwind in each sector.
        out.append((EYE[:, j] * amplitude, independent.conj().T @ (joint @ colour)))
    return out


def project_input(raw, selector):
    if selector == "original":
        return 1.0, raw
    op = S if selector == "symmetric" else MIXED
    column = op @ raw
    p = float(np.vdot(column, column).real)
    return p, column / np.sqrt(p)


def probabilities(components, name, sign, analyzer, phase=0):
    frame = EYE if analyzer == "words" else PERM
    effects = instrument(name, sign)
    matched = np.zeros((2, 8, 2))
    retarder = S + np.exp(1j * phase) * MIXED
    for v, c in components:
        f = np.clip(abs(np.vdot(D, c)) ** 2, 0, 1)
        for click, op in effects:
            new = op @ v
            if click:
                new = retarder @ new
            hist = abs(frame.conj().T @ new) ** 2
            matched[click, :, 0] += hist * f
            matched[click, :, 1] += hist * (1 - f)
    if abs(matched.sum() - 1) > 2e-11:
        raise ValueError("incomplete coincidence receiver")
    return matched


def band(n, k):
    return [
        float(betaincinv(n, k - n + 1, ALPHA / 2)) if n else 0.0,
        float(betaincinv(n + 1, k - n, 1 - ALPHA / 2)) if n < k else 1.0,
    ]


def fraction(n, k):
    return {"count": int(n), "rate": n / k, "interval": band(n, k)}


def sample(p, formation, filter_p, analyzer, total, sign, rng):
    entry = release.enter(formation, SHOTS, rng)
    passed = int(rng.binomial(entry[-1], round(filter_p, 14)))
    hist = np.array(release.draw(p.ravel(), passed, rng)).reshape(2, 8, 2)
    marks = K if analyzer == "words" else PERM_MARKS
    wrong = int(
        hist[0, marks != total, :].sum() + hist[1, marks != total + sign, :].sum()
    )
    target = (
        {1: 4, 2: 3}.get(total + sign, 7 if sign > 0 else 0)
        if analyzer == "words"
        else 3 * (total + sign) - 1
    )
    if total + sign in (0, 3):
        target = 0 if total + sign == 0 else 7
    clicked = int(hist[1].sum())
    matched = int(hist[1, target].sum())
    return {
        "first_formation_refusals_then_accepted": entry,
        "filter_refusal_accept": [entry[-1] - passed, passed],
        "donor_transfer_tag_colour": hist.tolist(),
        "transfer": fraction(clicked, passed),
        "target_and_transfer": fraction(matched, passed),
        "target_transfer_and_colour": fraction(int(hist[1, target, 0]), passed),
        "any_colour_pass": fraction(int(hist[:, :, 0].sum()), passed),
        "wrong_total": wrong,
    }


def read_settings(components, survival, fp, total, rng, menu):
    verdict = {}
    for name in menu:
        sig = {}
        for motion, sign in (("inward", 3 - 2 * total), ("outward", 2 * total - 3)):
            sig[motion] = {
                reader: sample(
                    probabilities(components, name, sign, reader),
                    survival,
                    fp,
                    reader,
                    total,
                    sign,
                    rng,
                )
                for reader in ("words", "permutation")
            }
        verdict[name] = sig
    return verdict


def single_donor(rng):
    # A single available bit in each arm with a shared unit reference.
    out = []
    for n in (0, 1):
        a = np.eye(2)[:, n]
        T = np.array([[0.0, 0.0], [0.5, 0.0]])
        t = T if n == 0 else T.T
        top = root_positive(np.eye(2) - t.T @ t) @ a
        bottom = t @ a
        prob = np.array([abs(top) ** 2, abs(bottom) ** 2]).ravel()
        data = np.array(release.draw(prob, SHOTS, rng)).reshape(2, 2)
        out.append(
            {
                "source_mark": n,
                "donor_stay_transfer_by_final_mark": data.tolist(),
                "transfer": fraction(int(data[1].sum()), SHOTS),
            }
        )
    return out


def run(stock):
    banks = [np.random.default_rng(seed) for seed in SEEDS]
    calibrations = [single_donor(rng) for rng in banks]
    sources = {}
    for total, (_, sites, word, stocks) in sorted(
        release.gateway.paths(stock["gateway_preparation"]).items()
    ):
        if total not in (1, 2):
            continue
        name = {1: "neutron", 2: "proton"}[total]
        raw = EYE[:, int("".join(map(str, word)), 2)]
        coloured, formation = release.gateway.alternating(
            release.measure.tensor(stocks).reshape((3,) * 3), 12
        )
        colour = coloured.ravel() / np.linalg.norm(coloured)
        row = {"addresses": sites, "word": "".join(map(str, word)), "labs": []}
        for rng in banks:
            cases = {}
            for sel in ("original", "mixed", "symmetric"):
                fp, initial = project_input(raw, sel)
                comp = branches(initial, colour, stock, sites, False)
                cases[sel] = read_settings(
                    comp,
                    formation,
                    fp,
                    total,
                    rng,
                    ("coherent", "which site", "swapped partner"),
                )
                deployed = branches(initial, colour, stock, sites, True)
                cases[sel + " after native word"] = read_settings(
                    deployed,
                    formation,
                    fp,
                    total,
                    rng,
                    ("native uncoupled", "coherent"),
                )
            interference = {}
            sign = 3 - 2 * total
            for name2 in ("coherent", "which site"):
                retarder = {}
                for s, phase in (("zero", 0), ("quarter", np.pi / 2), ("half", np.pi)):
                    p = probabilities([(raw, colour)], name2, sign, "words", phase)
                    retarder[s] = sample(p, formation, 1, "words", total, sign, rng)
                interference[name2] = retarder
            row["labs"].append(
                {
                    "inputs": cases,
                    "opposite_original_word_after_mixed_phase": interference,
                }
            )
        sources[name] = row
    return {
        "schema": "oph.mv.nucleon.material-doublet.v1",
        "seeds": list(SEEDS),
        "launches_per_bank": SHOTS,
        "confidence": 0.99,
        "comparison_budget": 8192,
        "permutation_analyzer_order": PERM_NAMES,
        "word_analyzer_order": [f"{v:03b}" for v in range(8)],
        "histogram_axes": [
            "donor stayed, transferred",
            "terminal material tag",
            "determinant passed, failed",
        ],
        "source_sha256": hashlib.sha256(
            (release.HERE / "bookings.json").read_bytes()
        ).hexdigest(),
        "one_site_donor": calibrations,
        "targets": sources,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument(
        "--archive",
        type=Path,
        help="also verify the archive rows and reciprocal endpoints",
    )
    args = parser.parse_args()
    stock = json.loads((release.HERE / "bookings.json").read_bytes())
    if args.archive and release.extract(args.archive) != stock:
        raise ValueError("gateway source differs from original archive")
    result = run(stock)
    data = json.dumps(result, separators=(",", ":")) + "\n"
    file = HERE / "results.json"
    if args.check:
        if file.read_text() != data:
            raise SystemExit("Material exchange counts differ.")
        print("Both gateway preparations and every charge-exchange bank reproduced.")
    else:
        file.write_text(data)
        print(file)


if __name__ == "__main__":
    main()
