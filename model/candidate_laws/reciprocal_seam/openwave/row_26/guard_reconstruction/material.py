"""Infer birth-sign agreement from the colour counts of three matched receiver banks."""

import argparse
from functools import cache
from hashlib import sha256
from itertools import permutations
import json
from math import ceil, floor, log, sqrt
from pathlib import Path

import numpy as np

from tools.strict_json import load as load_json, loads
from ....electric import repair_terms
from ...receipts import matches, matches_records
from ..four_routes.guards import BIRTHS, SHARED, census, coarse_rule, load
from ..rim_capacity import marked_material as material


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "material.json"
BOOK = HERE.parent / "agreed_records" / "receipt.json"
PATHS = HERE.parent / "rim_capacity" / "marked-material.json"
N = 2**32  # Independently prepared virtual trials per receiver and launch colour.
ALPHA = 0.01
SEED = 260337
BANKS = ("shared", "private", "single")
SINGLE = np.array([0] + [1/5] * 5 + [0])
# These source and dial settings are disclosed only to the generator and scoring code.
# The two shifted mixture panels have different receiver charts and exposures.
PANELS = (
    ("ordinary", 6/11, 1.913, 1.0, False),
    ("held", 25/44, 1.913, 1.0, False),
    ("held_chart", 25/44, 2.127, 0.72, False),
    ("high_agreement", 7/8, 1.873, 0.88, False),
    ("parked", 25/44, 0.0, 0.72, False),
    ("zero_load_penalty", 25/44, 1.913, 1.0, True),
)


@cache
def source():
    book, paths = load_json(BOOK), load_json(PATHS)
    if book["manifests"] != material.MANIFESTS or paths["manifest_sha256"] != material.MANIFESTS:
        raise ValueError("Mismatched Level 202 cuts")
    if paths["wasm_sha256"] != book["wasm_sha256"] or paths["paths"] != list(map(list, material.PORTS)):
        raise ValueError("Mismatched receiver route or Collider kernel")
    rule = coarse_rule()
    report, openings = census(SHARED, BIRTHS, rule)
    archived = {tuple(r["opening"]): (tuple(r["signs"]), r["weight"]) for r in book["opening_words"]}
    if archived != openings or report["owners"] != book["owners"]:
        raise ValueError("Material repair and archived double-birth records disagree")
    laws = {}
    for bank, owner in (("shared", material.GUARD), ("private", material.PRIVATE)):
        idx = report["owners"].index(owner)
        conditional = np.zeros((2, 7))
        for word, (signs, weight) in openings.items():
            # Each guard is a spectator of the formed births. Validate its final load.
            post = list(word)
            for a, b in SHARED:
                i, j = report["owners"].index(a), report["owners"].index(b)
                post[i], post[j] = rule[post[i], post[j]]
                if post[idx] != word[idx]:
                    raise ValueError("A primary comparison changed the guard")
            group = int(signs[0] == signs[1])
            labels = ((0,), (1, 2, 3, 4, 5), (6,))[post[idx]]
            conditional[group, list(labels)] += weight / len(labels)
        conditional /= conditional.sum(axis=1, keepdims=True)
        laws[bank] = conditional
    laws["single"] = np.stack((SINGLE, SINGLE))
    if not (np.array_equal(laws["shared"][0], SINGLE)
            and np.array_equal(laws["shared"][1], laws["private"][1])
            and np.array_equal(laws["private"][0], laws["private"][1])):
        raise ValueError("Three-bank conditional identity fails")
    return laws, book, report


@cache
def spectrum(label, launch, zero_penalty=False):
    h, codes, start = material.generator(label, launch, (0, 1))
    if zero_penalty:
        # Keep every named swap, charge pointer, colour symmetry and enrolled edge.
        configs = sorted(set(permutations((launch, material.NEUTRAL, label))))
        potential = [sum(material.KAPPA * (load(a) - load(b))**2 for a, b in zip(q, q[1:]))
                     for q in configs]
        h = h - np.diag(potential)
    e, v = np.linalg.eigh(h)
    # Receiving counter values are +1 (red), -1 (green), and 0 (all other outcomes).
    return e, v, v[start], codes, 2 * np.linalg.norm(h, ord=np.inf)


def detector(exposures, zero_penalty=False):
    """Conditional probabilities indexed by exposure, seven guard stocks, launch and output."""
    exposures = np.atleast_1d(exposures)
    result = np.empty((len(exposures), 7, 2, 3))
    for label in range(7):
        for j, launch in enumerate((material.RED, material.GREEN)):
            e, v, start, codes, _ = spectrum(label, launch, zero_penalty)
            psi = (np.exp(-1j * np.outer(exposures, e)) * start) @ v.T
            probs = abs(psi)**2
            result[:, label, j, :] = np.column_stack(
                [probs[:, codes == code].sum(axis=1) for code in (1, -1, 0)])
    if np.max(abs(result.sum(axis=-1) - 1)) > 2e-13:
        raise ValueError("Incomplete receiving colour register")
    return result


def generate_counts(laws, x, exposure, faithful, zero_penalty, rng):
    responses = detector(exposure, zero_penalty)[0]
    # A slipped chart occasionally reports a launch-correlated colour or no colour.
    # This applies the same affine transformation to every signed material gain.
    slips = np.array([[0.55, 0.15, 0.30], [0.15, 0.55, 0.30]])
    counts = {}
    for name in BANKS:
        loads = (1-x) * laws[name][0] + x * laws[name][1]
        outputs = faithful * np.einsum("q,qjk->jk", loads, responses) + (1-faithful) * slips
        counts[name] = [rng.multinomial(N, row/row.sum()).tolist() for row in outputs]
    return counts


def gain(counts):
    n = np.asarray(counts)
    if (n.shape != (2, 3) or n.dtype.kind not in "iu" or np.any(n < 0)
            or np.any(n > N) or not np.all(n.sum(axis=1) == N)):
        raise ValueError("Missing or invalid red, green or other counts")
    red, green = n.astype(np.int64, copy=False)
    return float((red[0] - red[1] - green[0] + green[1]) / (2*N))


def envelope(lower, upper):
    # Round outwards when recording numerical limits in the compact JSON.
    return [floor(lower * 1e10)/1e10, ceil(upper * 1e10)/1e10]


def invert(gains, eps):
    """Invert the three-bank contrast for x in [0,1], keeping weak and incompatible panels."""
    s, p, u = (gains[k] for k in BANKS)
    difference = p - u
    if difference == 0:
        return [0, 1] if abs(s-u) <= 2*eps else None
    left, right = sorted(((s-u-2*eps)/difference, (s-u+2*eps)/difference))
    return envelope(max(0, left), min(1, right)) if max(0, left) <= min(1, right) else None


def invert_full(counts, eps):
    """Keep x compatible with every output probability of each launch on all three banks."""
    lo, hi = 0, 1
    for launch in range(2):
        for outcome in range(3):
            rates = {k: counts[k][launch][outcome]/N for k in BANKS}
            feasible = invert(rates, eps)
            if feasible is None:
                return None
            lo, hi = max(lo, feasible[0]), min(hi, feasible[1])
    return [lo, hi] if lo <= hi else None


@cache
def exposure_band():
    # Bound every interpolation cell over the commissioned chart. For an observable A
    # with norm <= 1, |<A>''| <= 4 ||H||² by the double commutator. Convex averaging
    # preserves the bound, as does half the difference of the two launch readouts.
    nodes = np.linspace(1.5, 2.25, 1025)
    laws, _, _ = source()
    outcomes = np.einsum("q,tqjk->tjk", laws["private"][0], detector(nodes))
    gains = (outcomes[:, 0, 0] - outcomes[:, 0, 1] - outcomes[:, 1, 0] + outcomes[:, 1, 1])/2
    bound = max(spectrum(q, l)[-1] for q in range(7) for l in (material.RED, material.GREEN))**2
    margin = bound * (nodes[1]-nodes[0])**2 / 8 + 1e-12
    return nodes, np.minimum(gains[:-1], gains[1:])-margin, np.maximum(gains[:-1], gains[1:])+margin


def dial_interval(observed, eps):
    nodes, lo, hi = exposure_band()
    hits = np.flatnonzero((lo <= observed+eps) & (hi >= observed-eps))
    return envelope(nodes[hits[0]], nodes[hits[-1]+1]) if len(hits) else None


def predict_shared(source_interval, private, single, eps):
    # Positive mixture weights sum to one, so the two reference errors cost at most eps.
    endpoints = [single + x*(private-single) for x in source_interval]
    return envelope(min(endpoints)-eps, max(endpoints)+eps)


def witness(book, x, rng):
    # A fresh vacant witness interrogates each possible guard opening through the
    # native electric write. No colour-bank counts enter this generator.
    totals = np.zeros(2)
    moved = np.zeros(2)
    for record in book["opening_words"]:
        group = int(record["signs"][0] == record["signs"][1])
        weight = record["weight"]
        guard = (0, material.NEUTRAL, 6)[record["guard"]]
        probability = sum(abs(t.amplitude)**2 for t in repair_terms(guard, 0) if load(t.right) == 1)
        moved[group] += float(probability) * weight
        totals[group] += weight
    p = float(np.array([1-x, x]) @ (moved / totals))
    successes = int(rng.binomial(N, p))
    return [successes, N-successes]


def measure():
    laws, book, book_totals = source()
    runs = []
    # Each launch has N independent [-1,1] readings. Half their mean difference
    # has two-sided Hoeffding tail 2 exp(-N eps²). Reserve a familywise budget
    # for all three gains and the independent binary witness on every panel.
    comparisons = 4*len(PANELS)
    eps = sqrt(log(2*comparisons/ALPHA)/N)
    witness_eps = eps / sqrt(2)
    # Separate simultaneous family for all categories. Each marginal count is
    # binomial even though the three bins at a given launch are dependent.
    full_comparisons = len(PANELS)*len(BANKS)*2*3
    full_eps = sqrt(log(2*full_comparisons/ALPHA)/(2*N))
    streams = np.random.SeedSequence(SEED).spawn(2*len(PANELS))
    for i, (name, x, exposure, faithful, altered) in enumerate(PANELS):
        counts = generate_counts(laws, x, exposure, faithful, altered, np.random.default_rng(streams[2*i]))
        gains = {k: gain(counts[k]) for k in BANKS}
        interval = invert(gains, eps)
        outside = witness(book, x, np.random.default_rng(streams[2*i+1]))
        witness_interval = envelope(max(0, outside[0]/N-witness_eps), min(1, outside[0]/N+witness_eps))
        forecast = envelope(interval[0]/12, interval[1]/12) if interval else None
        # The unmodified, unit-gain private-bank chart is an independent dial control.
        dial = dial_interval(gains["private"], eps) if faithful == 1 else None
        runs.append(dict(name=name, counts=counts, material_gains={k: round(v, 12) for k,v in gains.items()},
                         gain_half_width=ceil(eps*1e12)/1e12, source_interval=interval,
                         full_record_source_interval=invert_full(counts, full_eps),
                         claimed_native_dial_interval=dial, forecast_vacant_witness=forecast,
                         witness_move_quiet=outside, witness_interval=witness_interval,
                         generating_settings=dict(agreement=x, booked_exposure=exposure, faithful=faithful,
                                                  zero_load_penalty=altered)))
    by_name = {r["name"]: r for r in runs}
    shifted = by_name["held_chart"]["counts"]
    predictions = {
        name: predict_shared(by_name[name]["source_interval"], gain(shifted["private"]),
                             gain(shifted["single"]), eps)
        for name in ("ordinary", "held")
    }
    recorded = gain(shifted["shared"])
    predictions["observed_shared"] = envelope(recorded-eps, recorded+eps)
    return dict(release=book["release"], manifest_sha256=book["manifests"], wasm_sha256=book["wasm_sha256"],
                source_receipts_sha256={f.parent.name+"/"+f.name: sha256(f.read_bytes()).hexdigest()
                                        for f in (BOOK, PATHS)},
                paths=[list(p) for p in material.PORTS],
                ordinary_six_owner_book=dict(all_openings=book_totals["total"], both_births=book_totals["both_birth_weight"],
                                             sign_pair_counts_including_missing=book_totals["counts"]),
                conditional_guard_labels={
                    k:v.tolist() for k,v in laws.items()}, seed=SEED, trials_per_colour=N,
                confidence_family=1-ALPHA, gains_and_witnesses_in_family=comparisons,
                full_record_confidence_family=1-ALPHA, launch_outcome_rates_in_family=full_comparisons,
                full_record_rate_half_width=ceil(full_eps*1e12)/1e12,
                read_order=["red", "green", "other"], panels=runs,
                held_chart_shared_forecast=predictions)


def verified_material_receipt():
    """Replay the booked acquisition and bind the exact bytes used by downstream readers."""
    raw = RECEIPT.read_bytes()
    recorded = loads(raw.decode("utf-8"))
    if not matches_records(recorded, measure()):
        raise ValueError("Material receiver receipt differs from the native acquisition")
    return recorded, sha256(raw).hexdigest()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = measure()
    if args.verify:
        if not matches(RECEIPT, result):
            raise SystemExit("Material receiver counts or inference differ")
        print("Verified three-bank receiver counts, continuous intervals and independent witness panels.")
    else:
        print(json.dumps(result, indent=2))
