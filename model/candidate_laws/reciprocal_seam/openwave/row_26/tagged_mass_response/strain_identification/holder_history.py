"""Weigh the matched stationary chamber from three records on a single spoke."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.linalg import expm

from ..released_source import release
from . import joint_support

HERE = Path(__file__).resolve().parent
STOCKS = (1, 4, 5)  # colour 1, neutral weak, charged weak
SELECTOR_HASH = "f0887dc9533b51473ee6f4df99d5f1a1a1503a55bd31d77190bc7ee342873a00"
SOURCE_HASH = "69ead09a6409e5727b32e383d4f98708dfc952b2569196a3ab5aa0bad5f535ea"
SHOTS_PER_SPOKE = 2**22


def projections(words, leaf):
    return [sp.diag(*[int(word[0][leaf] == stock) for word in words]) for stock in STOCKS]


def exact_meter(words, edges, swaps, h):
    """Check the effect and free-response coefficient as operators on every word and coherence."""
    identity = sp.eye(len(words))
    different = []
    changes = []
    first_work = []
    for edge_index, (left, right) in enumerate(edges):
        diagonal = sp.diag(*[int(stocks[left] != stocks[right]) for stocks, _ in words])
        different.append(diagonal)
        if edge_index == 0:
            continue
        projectors = projections(words, right)
        parity = [(identity + sign * swaps[edge_index]) / 2 for sign in (1, -1)]
        effect = sp.zeros(len(words))
        leading = sp.zeros(len(words))
        after = sp.zeros(len(words))
        for first in projectors:
            other = identity - first
            after += first * h * first
            leading += first * h * other * h * first
            for meter in parity:
                effect += first * meter * other * meter * first
        assert effect == diagonal / 2 and leading == diagonal / 4
        odd = (identity - swaps[edge_index]) / 2
        assert after - h == diagonal / 2 - odd
        changes.append(effect)
        first_work.append(after - h)
    # The central sharp exchange and the following entire diagonal belong to
    # the holder algebra, as witnessed by their scores on every shared stock tuple.
    flux = sp.diag(*[fields[0] for _, fields in words])
    total_sharp_odd = sum(different, sp.zeros(len(words))) / 2
    residual = total_sharp_odd + (flux**2 - 3 * flux)/8
    table = {}
    for index, (stocks, _) in enumerate(words):
        score = different[0][index, index], residual[index, index]
        assert table.setdefault(stocks[2:], score) == score
    return sum(changes, sp.zeros(len(words))) / 4, sum(first_work, sp.zeros(len(words))) / 4


def nonselective_outcomes(density, before, maps):
    """Rows are first stock, middle instrument outcome, and second stock, in that order."""
    rows = np.zeros((len(before), len(maps), len(before)))
    for i, first in enumerate(before):
        branch = first @ density @ first
        for k, op in enumerate(maps):
            final = op @ branch @ op.conj().T
            for j, last in enumerate(before):
                rows[i, k, j] = np.trace(last @ final).real
    if rows.min() < -1e-12 or abs(rows.sum() - 1) > 1e-12:
        raise ValueError("Intermediate outcomes do not define a complete record distribution")
    rows = np.maximum(rows, 0)
    return rows / rows.sum()


def changed(rows):
    return sum(rows[i, :, j].sum() for i in range(len(rows)) for j in range(len(rows)) if i != j)


def sample(densities, words, edges, swaps, h, nodes):
    rng = np.random.default_rng(20261209286)
    identity = np.eye(len(words))
    live = expm(-1j * h)  # one matched joint contact action
    data = {}
    # A panel fixes equal numbers of fresh copies on each of the four spokes.
    for setting in ("parity", "live", "parked"):
        arms = []
        for density in densities:
            records, probability, hits = [], 0., 0
            for k, (_, leaf) in enumerate(edges[1:], start=1):
                first = [np.array(p, float) for p in projections(words, leaf)]
                if setting == "parity":
                    swap = np.array(swaps[k], float)
                    maps = [(identity + swap)/2, (identity - swap)/2]
                else:
                    maps = [live] if setting == "live" else [identity]
                p = nonselective_outcomes(density, first, maps)
                bank = rng.multinomial(SHOTS_PER_SPOKE, p.ravel()).reshape(p.shape)
                records.append({"owner_row": nodes[leaf], "bank": bank.tolist()})
                probability += changed(p)/4
                hits += int(changed(bank))
            arms.append({"change_probability": round(probability, 12), "changes": hits, "records": records})
        n = 4 * SHOTS_PER_SPOKE
        contrast = arms[0]["change_probability"] - arms[1]["change_probability"]
        estimate = (arms[0]["changes"] - arms[1]["changes"])/n
        # Hoeffding for the difference of two stratified sample means of Bernoulli data.
        # Source dwell spectral error and 32-bit mixture rounding as in the source receipt.
        preparation_bound = 2*math.sqrt(30)*1e-8 + 24/2**32
        error = math.sqrt(math.log(200)/n) + preparation_bound
        low = math.floor((estimate-error)*1e9)/1e9
        high = math.ceil((estimate+error)*1e9)/1e9
        assert low <= contrast <= high
        data[setting] = {"arms": arms, "contrast": round(contrast, 12), "estimate": round(estimate, 12),
                         "interval_99": [low, high]}
    assert data["parity"]["interval_99"][1] < 0 and data["live"]["interval_99"][1] < 0
    assert all(arm["changes"] == 0 for arm in data["parked"]["arms"])
    return data


def run(run_directory):
    if not __debug__:
        raise RuntimeError("Scientific assertions must be enabled")
    selector_bytes = (HERE / "result.json").read_bytes()
    assert hashlib.sha256(selector_bytes).hexdigest() == SELECTOR_HASH
    assert hashlib.sha256((release.HERE / "source.json").read_bytes()).hexdigest() == SOURCE_HASH
    source = json.loads(selector_bytes)
    nodes, edges, _ = release.archive(run_directory)
    words, terms, swaps, _ = release.chamber(edges)
    h = sum(terms, sp.zeros(len(words)))
    effect, first_work = exact_meter(words, edges, swaps, h)
    delta_e = sp.Rational(source["delta_energy_exact"])
    exact_change = -sp.Rational(9,16)*delta_e
    exact_after = sp.Rational(7,16)*delta_e
    exact_live = exact_change / 2
    values, basis = np.linalg.eigh(np.array(h, float))
    assert min(np.diff(values)) > 0
    inputs = [np.array(q, float) for q in joint_support.input_operators(swaps)]
    settings = [s["setting"] for s in source["signed_selector"]]
    assert settings == json.loads(json.dumps(joint_support.SELECTION))
    weights = [sp.Rational(s["quota"]) for s in source["signed_selector"]]
    assert sum(q for q in weights if q > 0) == -sum(q for q in weights if q < 0) == 1
    densities = []
    for sign in (1,-1):
        initial = sum(float(max(sign*q, 0))*a for q, a in zip(weights, inputs))
        densities.append((basis * np.diag(basis.T @ initial @ basis)) @ basis.T)
    difference = densities[0] - densities[1]
    assert abs(np.trace(np.array(effect, float) @ difference) - float(exact_change)) < 1e-13
    assert abs(np.trace(np.array(first_work+h, float) @ difference) - float(exact_after)) < 1e-13
    records = sample(densities, words, edges, swaps, np.array(h, float), nodes)
    low, high = records["parity"]["interval_99"]
    return {"release": source["release"], "manifest_sha256": source["manifest_sha256"],
            "source_snapshot_sha256": SOURCE_HASH, "selector_sha256": SELECTOR_HASH,
            "stock_codes": list(STOCKS), "parity_order": ["even", "odd"],
            "arms": ["positive", "negative"], "shots_per_spoke_per_arm_per_setting": SHOTS_PER_SPOKE,
            "random_seed": 20261209286, "central_owners": nodes[:2], "holders": nodes[2:],
            "source_energy": round(float(delta_e), 12),
            "parity_flip_per_energy": "-9/16", "live_quadratic_per_energy_uniform_spoke": "-9/32",
            "remaining_energy_after_first_read_fraction": "7/16",
            "energy_after_first_read": round(float(exact_after), 12),
            "predicted_parity_flip_contrast": round(float(exact_change), 12),
            "predicted_live_quadratic": round(float(exact_live), 12),
            "energy_from_parity_counts": round(-16*records["parity"]["estimate"]/9, 12),
            "energy_from_parity_interval_99": [math.floor(-16*high/9*1e9)/1e9,math.ceil(-16*low/9*1e9)/1e9],
            "settings": records}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-directory", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.run_directory)
    receipt = HERE / "holder-history.json"
    if args.verify:
        if result != json.loads(receipt.read_text()):
            raise SystemExit("Holder history differs from the registered replay")
    else:
        receipt.write_text(json.dumps(result, indent=2) + "\n")
    for name, row in result["settings"].items():
        print(name, row["contrast"], row["estimate"], row["interval_99"])
    print("Source contrast and 99% interval", result["energy_from_parity_counts"], result["energy_from_parity_interval_99"])
