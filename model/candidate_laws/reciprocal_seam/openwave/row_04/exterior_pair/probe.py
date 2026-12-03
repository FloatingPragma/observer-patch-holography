"""Two vacant neighbours tap opposite ends of the same v3 pair during ordinary service.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import (
    DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP, charged_write,
)
from ..free_meter import effects
from ...row_30.cross_level import require


HERE = Path(__file__).resolve().parent
WEAK = (WEAK_UP, WEAK_DOWN)
SIGNS = ("minus", "outside", "plus")
N = len(LOADS)


def write_basis():
    stocks = list(product(range(N), repeat=2))
    columns = [charged_write(*pair) for pair in stocks]
    labels = sorted(set().union(*columns))
    index = {label: i for i, label in enumerate(labels)}
    W = sp.SparseMatrix(len(labels), len(stocks), {
        (index[label], j): amplitude
        for j, column in enumerate(columns) for label, amplitude in column.items()
    })
    require(W.H * W == sp.eye(len(stocks)), "Blank write is not isometric")
    return stocks, labels, W


def strict_density(stocks, labels, W, orientation):
    coin_states = {}
    for row, (coin, contrast, a, b) in enumerate(labels):
        amplitude = W[row, stocks.index(orientation)]
        if amplitude:
            require((a, b) in product(WEAK, repeat=2), "Strict branch left weak sector")
            vector = coin_states.setdefault((coin, contrast), sp.zeros(4, 1))
            vector[2 * WEAK.index(a) + WEAK.index(b)] = amplitude
    return sum((v * v.H for v in coin_states.values()), sp.zeros(4))


def tap(stocks, labels, W, receiver, meter):
    # V includes all blank input columns for the undo; only two columns are
    # populated by our source. The external stock is initially vacant.
    inputs = [(VACANT, w) if receiver == 0 else (w, VACANT) for w in WEAK]
    selected = [stocks.index(pair) for pair in inputs]
    source = W[:, selected]
    index = {label: i for i, label in enumerate(labels)}
    projected = sp.zeros(*source.shape)
    for (i, j), amplitude in source.todok().items():
        label = labels[i]
        for code in range(N):
            coefficient = meter[code, label[2 + receiver]]
            if coefficient:
                target = list(label)
                target[2 + receiver] = code
                projected[index[tuple(target)], j] += coefficient * amplitude
    measured = projected.H * projected
    returned = W.H * projected
    require(all(i in selected for i, _ in returned.todok()),
            "Clean return changed the sharp booking for a subsequent contact")
    clean = returned.H * returned
    return clean, measured - clean


def tree(density, taps):
    # The first failed return ends the attached history. A later failed
    # return still has an external outcome, which we retain.
    def weight(first, second):
        return sp.trace(density * sp.kronecker_product(first, second))
    leaves = {}
    for s, (first, failed) in taps.items():
        leaves[f"{s}/failed"] = weight(failed, sp.eye(2))
        for t, (clean, failure) in taps.items():
            leaves[f"{s}/clean/{t}/clean"] = weight(first, clean)
            leaves[f"{s}/clean/{t}/failed"] = weight(first, failure)
    require(sum(leaves.values()) == 1 and all(p >= 0 for p in leaves.values()),
            "Incomplete detector outcomes")
    return leaves


def exterior_after(stocks, W, receiver, meter, undo):
    """Read the untouched quiet return, or the alternative that bypasses staging."""
    inputs = [(VACANT, w) if receiver == 0 else (w, VACANT) for w in WEAK]
    selected = [stocks.index(pair) for pair in inputs]
    output = W.H * W[:, selected] if undo else sp.eye(len(stocks))[:, selected]
    local = sp.kronecker_product(meter, sp.eye(N)) if receiver == 0 else sp.kronecker_product(sp.eye(N), meter)
    return output.H * local * output


def run():
    stocks, labels, W = write_basis()
    singlet = strict_density(stocks, labels, W, (VACANT, DOUBLE))
    require(singlet == strict_density(stocks, labels, W, (DOUBLE, VACANT)), "Different strict outputs")
    marginals = [sp.Matrix(2, 2, lambda i, j: sum(singlet[2*i+k, 2*j+k] for k in range(2))),
                 sp.Matrix(2, 2, lambda i, j: sum(singlet[2*k+i, 2*k+j] for k in range(2)))]
    require(marginals == [sp.eye(2)/2, sp.eye(2)/2], "Nonuniform single-site read")
    flipped = sp.kronecker_product(sp.diag(1, -1), sp.eye(2))
    preparations = {"native_pair": singlet, "phase_flip": flipped * singlet * flipped.H,
                    "independent_marginals": sp.kronecker_product(*marginals)}
    shots = 4096
    seed = 2026120243
    hands = {}
    inactive = {}
    for axis_index, (axis, meters) in enumerate(zip("XYZ", effects(), strict=True)):
        taps = {}
        after = {}
        for sign, detector in zip(SIGNS, meters, strict=True):
            # The registered effects contain Gaussian dyadics (0, 1, ±1/2, ±i/2).
            meter = sp.Matrix(detector).applyfunc(lambda z: sp.nsimplify(z))
            require(meter.H == meter and meter * meter == meter, "Invalid exterior projector")
            taps[sign] = tap(stocks, labels, W, 0, meter)
            require(taps[sign] == tap(stocks, labels, W, 1, meter), "Orientation changes the tap")
            for protocol, undo in (("after_untapped_return", True), ("quiet_bypass", False)):
                effect = exterior_after(stocks, W, 0, meter, undo)
                require(effect == exterior_after(stocks, W, 1, meter, undo), "Control depends on orientation")
                after.setdefault(protocol, {})[sign] = effect
        for protocol, controls in after.items():
            for name, density in preparations.items():
                joint = {f"{s}/{t}": sp.trace(density * sp.kronecker_product(controls[s], controls[t]))
                         for s, t in product(SIGNS, repeat=2)}
                observed = {key: str(value) for key, value in joint.items() if value != 0}
                require(observed == {"outside/outside": "1"}, "Finished or bypassed contact produced a sign")
                inactive.setdefault(protocol, {}).setdefault(axis, {})[name] = observed
        require(sum((a + b for a, b in taps.values()), sp.zeros(2)) == sp.eye(2), "Incomplete tap")
        arms = {}
        for prep_index, (name, density) in enumerate(preparations.items()):
            leaves = tree(density, taps)
            signed = {(s,t): leaves[f"{s}/clean/{t}/clean"]
                      for s,t in product(("minus", "plus"), repeat=2)}
            opposite = signed["minus", "plus"] + signed["plus", "minus"]
            require(sum(signed.values()) == sp.Rational(1,16), "Signed coincidence rate differs")
            expected = {"native_pair": 1, "independent_marginals": sp.Rational(1,2),
                        "phase_flip": int(axis == "Z")}[name]
            require(opposite == expected / sp.Integer(16), "Wrong external correlation")
            rng = np.random.default_rng(np.random.SeedSequence([seed, axis_index, prep_index]))
            counts = rng.multinomial(shots, [float(p) for p in leaves.values()])
            arms[name] = {
                "both_clean_and_signed": str(sum(signed.values())),
                "opposite_given_both_clean_and_signed": str(opposite / sum(signed.values())),
                "probability_and_simulated_count": {
                    key: [str(p), int(n)] for (key, p), n in zip(leaves.items(), counts, strict=True)}
            }
        hands[axis] = arms
    return {"release": "20261201-versioned-v3", "shots_per_axis_and_arm": shots,
            "PCG64_seed": seed, "stock_order": list(WEAK), "meters": hands,
            "exterior_controls_nonzero_outcomes": inactive}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = run()
    if args.verify:
        require(result == json.loads((HERE / "meter-laws.json").read_text()), "Meter replay differs")
        print("Verified both strict orientations, both exterior locations, nine panels and all return outcomes.")
    else:
        print(json.dumps(result, indent=2))
