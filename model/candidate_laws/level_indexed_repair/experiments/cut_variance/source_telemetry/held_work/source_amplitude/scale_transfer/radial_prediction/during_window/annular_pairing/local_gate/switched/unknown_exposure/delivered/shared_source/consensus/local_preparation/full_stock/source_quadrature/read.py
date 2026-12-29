"""Read the same source placement and stock at three cuts, then test held exposures."""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations
import json
from math import lcm, prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CONSENSUS = HERE.parents[2]
UNKNOWN = CONSENSUS.parents[2]
SCALE = next(p for p in HERE.parents if p.name == "scale_transfer")
lab = run_path(str(SCALE.parent / "disjoint_cuts.py"))
source = run_path(str(UNKNOWN / "cases.py"))
common = run_path(str(CONSENSUS / "read.py"))


def observed():
    archive = lab["load"](lab["CUT"] / "books-202-1500.json.gz")
    pars = json.loads((CONSENSUS / "volume_variation/joint.json").read_text())
    joint = {k: list(zip(v["4"], v["43"], strict=True)) for k, v in pars.items()}
    cells = {k: common["partition"](v["4"], v["43"]) for k, v in pars.items()}
    sites = {int(h): row for h, row in archive["sites"].items()}
    pairs = archive["sourcePairs"]
    assert pairs == [[0, 3], [2, 9], [4, 13], [6, 1]]
    a, b = lab["A"], lab["B"]
    edges = [lab["boundary"](region, sites) for region in (a, b, a | b)]
    assert list(map(len, edges)) == [7, 20, 25]
    atoms, cuts = {}, {}
    checks = 0
    for key, start, _, _, prior, _, _ in source["cases"]():
        seed, m, arm = key.split("/")
        if seed != "1500" or arm not in joint:
            continue
        m = int(m)
        assert sites == start
        raw = archive["modes"]["location"]["runs"][str(m)]
        assert prior == raw["words"]
        # At the end of placement each working home has cleared its surplus.
        # Outgoing less incoming therefore identifies a fresh grant at that home.
        local = {}
        for h in (v for pair in pairs for v in pair):
            words = bytes.fromhex(prior.get(str(h), ""))
            local[h] = sum(1 if (x & 7) < 3 else -1 for x in words)
        flags = [local[v] for u, v in pairs]
        assert all(local[u] + local[v] == 1 and local[v] in (0, 1) for u, v in pairs)
        assert sum(x << i for i, x in enumerate(flags)) == m
        funded = [h for h, x in local.items() if x]
        sides = lab["counts"](raw, sites, funded, archive["sink"])
        nets = [
            sum(sides.get(out, 0) - sides.get(inc, 0) for out, inc in e) for e in edges
        ]
        assert nets == [
            2 - flags[2] - flags[3],
            2 - flags[0] - flags[1],
            4 - sum(flags),
        ]
        assert cuts.setdefault(m, nets) == nets
        assert atoms.setdefault(m, flags) == flags
        checks += 1
    assert checks == 32 and len(atoms) == 16
    assert [len({joint["annulus"][m] for m in c}) for c in cells["annulus"]] == [
        2,
        1,
        3,
        2,
    ]
    # The four measured shared outcomes are exactly the four branch questions below.
    for cell, (j, x, k, y) in zip(
        cells["annulus"],
        [(1, 0, 3, 0), (1, 1, 2, 0), (1, 0, 3, 1), (1, 1, 2, 1)],
        strict=True,
    ):
        assert cell == [m for m in range(16) if atoms[m][j] == x and atoms[m][k] == y]
    survey, examples, predictions = run_path(str(HERE / "reports.py"))["measure"](
        lab, source["reader"], archive
    )
    paired = {}
    for j, target in ((2, 4), (3, 6)):
        paired[j] = [
            survey[str(m), target][0] - survey[str(m), target][1] for m in range(16)
        ]
        assert paired[j] == [2 - atoms[m][1] - atoms[m][j] for m in range(16)]
    target = {m: i for i, c in enumerate(cells["annulus"], 1) for m in c}
    assert all(predictions[m, 0] == target[m] for m in range(16))
    misses = [m for m in range(16) if predictions[m, 1] != target[m]]
    assert misses == [12, 13]
    return (
        [atoms[i] for i in range(16)],
        [cuts[i] for i in range(16)],
        cells,
        joint,
        paired,
        examples,
    )


def exposure(bits, probability):
    weights = [probability(b) for b in bits]
    assert all(w > 0 for w in weights) and sum(weights) == 1
    return weights


def bernoulli(bit, p):
    return p if bit else 1 - p


def independent(bits, q):
    return exposure(
        bits, lambda b: prod(bernoulli(x, p) for x, p in zip(b, q, strict=True))
    )


def covariance(x, y, weights):
    def mean(z):
        return sum(v * p for v, p in zip(z, weights, strict=True))

    return mean([u * v for u, v in zip(x, y, strict=True)]) - mean(x) * mean(y)


def shared(weights, cells):
    return [sum(weights[m] for m in cell) for cell in cells]


def main():
    bits, readings, cells, joint, paired, examples = observed()
    full = [F(2, 8), F(1, 8), F(3, 8), F(2, 8)]
    gates = lab["load"](HERE.parent / "gate-books.json.gz")
    native = []
    sweeps = {"twelve": 2, "thirteen": 3, "eleven-first": 2, "eleven-other": 1}
    for m in range(16):
        # Only one gate admits this original placement on both arms.
        selected = set()
        for arm in cells:
            [gate] = [
                g
                for g in sweeps
                if len(gates[f"{arm}/{m}/{g}"]["herald"]["sourcesAt4"]) == 3
            ]
            selected.add(gate)
        [common_gate] = selected
        native.append(F(sweeps[common_gate], 32))
    draws = {"equal placements": [F(1, 16)] * 16, "donor 2": native}
    for displacement in (F(-3, 16), F(0), F(3, 16)):
        r, low, top, high = [full[0] + displacement] + [
            v - displacement / 3 for v in full[1:]
        ]
        q1 = low + high
        q2, q3 = high / q1, top / (1 - q1)
        weights = independent(bits, [F(1, 2), q1, q2, q3])
        assert shared(weights, cells["annulus"]) == [r, low, top, high]
        assert shared(weights, cells["baseline"]) == [r, 1 - r]
        draws["independent " + str(displacement)] = weights

    def tied(b):
        cond = F(2, 3) if b[1] else F(3, 5)
        return (
            bernoulli(b[0], F(3, 8))
            * bernoulli(b[1], F(3, 8))
            * bernoulli(b[2], cond)
            * bernoulli(b[3], cond)
        )

    draws["equal variance at full stock"] = exposure(bits, tied)
    result = {}
    for name, weights in draws.items():
        obs = list(zip(*bits, strict=True))
        var = [covariance(x, x, weights) for x in obs]
        cov = [
            covariance(obs[i], obs[j], weights) for i, j in combinations(range(4), 2)
        ]
        nets = list(zip(*readings, strict=True))
        cut = [covariance(x, x, weights) for x in nets]
        assert (
            cut[0] == var[2] + var[3] + 2 * cov[-1]
            and cut[1] == var[0] + var[1] + 2 * cov[0]
        )
        assert cut[2] == sum(var) + 2 * sum(cov)
        dist = {arm: shared(weights, c) for arm, c in cells.items()}
        fullness = {
            arm: all(
                q == F(len({joint[arm][m] for m in c}), 8)
                for c, q in zip(cells[arm], dist[arm], strict=True)
            )
            for arm in cells
        }
        pair_var = [covariance(paired[j], paired[j], weights) for j in (2, 3)]
        for (j, c), value in zip(((2, cov[3]), (3, cov[4])), pair_var, strict=True):
            assert value == var[1] + var[j] + 2 * c
        if name.startswith("independent") or name == "equal placements":
            assert cov == [0] * 6
        if name == "independent 0":
            assert all(fullness.values()) and var == [
                F(1, 4),
                F(15, 64),
                F(2, 9),
                F(6, 25),
            ]
            assert cut[0] == F(104, 225) and max(var[1:]) - min(var[1:]) == F(4, 225)
        if name == "donor 2":
            assert all(fullness.values()) and cov[3:5] == [F(5, 128), F(-3, 128)]
        if name == "equal variance at full stock":
            assert all(fullness.values()) and var == [F(15, 64)] * 4
            assert cov[3:5] == [F(1, 64)] * 2 and max(map(abs, cov)) == F(1, 64)
        if name == "equal placements":
            assert (
                fullness == {"annulus": False, "baseline": True}
                and var == [F(1, 4)] * 4
            )
        size = lcm(*(w.denominator for w in weights))
        result[name] = dict(
            placementRepeats=[int(w * size) for w in weights],
            attempts=size,
            sourceVariance=list(map(str, var)),
            pairedCutVariance=list(map(str, pair_var)),
            pairCovariance=list(map(str, cov)),
            measuredCutVariance=list(map(str, cut)),
            countOnceFull=fullness,
            sharedWeights={k: list(map(str, v)) for k, v in dist.items()},
        )
    shifts = {
        "matched donor marginals": [
            -1,
            -1,
            2,
            2,
            -1,
            -1,
            0,
            0,
            1,
            1,
            -2,
            -2,
            1,
            1,
            0,
            0,
        ],
        "second matched placement programme": [
            0,
            0,
            1,
            1,
            0,
            0,
            -1,
            -1,
            -4,
            0,
            1,
            1,
            4,
            0,
            -1,
            -1,
        ],
        "within-cell control": [
            1 if m in (2, 11) else -1 if m in (3, 10) else 0 for m in range(16)
        ],
    }
    contrasts = {}
    for label, direction in shifts.items():

        def change(samples):
            return sum(w * x for w, x in zip(direction, samples, strict=True))

        assert sum(direction) == 0 and all(
            change(b) == 0 for b in zip(*bits, strict=True)
        )
        slopes = []
        for j in (2, 3):
            assert change(paired[j]) == 0
            slopes.append(change([n**2 for n in paired[j]]))
        observed_cells = [sum(direction[m] for m in grp) for grp in cells["annulus"]]
        c12, c13 = [F(v, 2) for v in slopes]
        assert observed_cells == [c13, -c12, -c13, c12]
        for direction_sign in (-1, 1):
            p = [
                v + F(direction_sign * n, 256)
                for v, n in zip(native, direction, strict=True)
            ]
            assert all(v > 0 for v in p) and sum(p) == 1
            for slope, samples in zip(slopes, paired.values(), strict=True):
                assert covariance(samples, samples, p) == covariance(
                    samples, samples, native
                ) + F(direction_sign * slope, 256)
        expected = {
            "matched donor marginals": [0, -8],
            "second matched placement programme": [-8, 0],
            "within-cell control": [0, 0],
        }
        assert slopes == expected[label]
        contrasts[label] = {
            "measuredCutVarianceSlopes": slopes,
            "annularCellSlopes": observed_cells,
            "baselineEntropyCoefficientLn3": int(c13),
            "annularEntropyCoefficientsLn3over2AndLn2": [int(c13), int(-c12)],
            "testedProbabilityStep": "1/256",
            "programme": "prescribed exposure over the sixteen measured placements",
        }
    return {
        "exposures": result,
        "matchedMargins": contrasts,
        "receiptExamples": examples,
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    encoded = json.dumps(main(), indent=2, sort_keys=True) + "\n"
    output = HERE / "readings.json"
    if opts.record:
        output.write_text(encoded)
    assert output.read_text() == encoded
    print(
        "Verified both shared stocks, five boundary counts and observer 43’s paid reports."
    )
