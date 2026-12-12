"""Compare local exchange contrasts with independent facing electrodes."""

import json
import subprocess
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations
from pathlib import Path

import numpy as np

from ...row_13.released_field.complete_sphere import enrollment
from ..closed_components.measure import MANIFESTS, RELEASE, require, sharp_basis
from ..modular_recovery.archive_check import check
from ..vacant_receiver.measure import MANIFEST, RUN, extract

HERE = Path(__file__).resolve().parent
REC = HERE.parents[1] / "row_13/recovered_constituents"


def show(counts):
    return {str(q): counts[q] for q in sorted(counts)}


def match(a, b):
    return sum(x != y for x, y in zip(a, b, strict=True))


def archive(folder, score, complement):
    saved = json.loads((HERE.parent / "vacant_receiver/gates.json").read_bytes())
    require(saved == extract(folder), "Material placement or withdrawn electrode")
    require(check(folder)["manifest_sha256"] == MANIFEST, "Reciprocity or release")
    m = json.loads((folder / "manifest.json").read_bytes())
    shot = json.loads((folder / "material/electric-summary.json").read_bytes())["shot"]
    keys = np.memmap(folder / "material/keys.u64", mode="r", dtype="<u8")
    loads = np.memmap(folder / "material/rows.u8", mode="r", dtype="u1").reshape(-1, 48)

    def tag(i):
        require(loads[i, 0] == loads[i, 1] <= 1, "Unknown retained material")
        return sharp_basis(int(loads[i, 0]), int(keys[i]), m["seed"], shot)

    weak = Counter()
    for _, _, _, _, near, far in saved["banks"]["weak_unit"]:
        require(near == -far and near <= 0, "Independent strict calibration")
        weak[near] += 1
    unit = -min(weak)
    require(unit > 0 and set(weak) == {0, -unit}, "Two strict alternatives")
    out = {}
    for name in ("vacant_receiver", "held_singles"):
        bank = saved["banks"][name]
        # Sharp material preparation is a replay, not either observer's opening word.
        pairs = [(tag(a), tag(b)) for a, _, b, _, *_ in bank]
        prediction = [score[y] - score[x] for x, y in pairs]
        data = [
            [a, b, x, y, str(q)]
            for (a, _, b, _, *_), (x, y), q in zip(bank, pairs, prediction, strict=True)
        ]
        observed, peer = [], []
        for _, _, _, _, a, b, c, d, e, f in bank:
            require(a == c == -d == -f and b == -e, "Facing electrode or inverse")
            observed.append(F(b - a, unit))
            peer.append(F(d - e, unit))
        require(prediction == observed == peer, "Unpredicted booked response")

        def alternate(x):
            return [x if i in complement else q for i, q in enumerate(score)]

        def errors(table, pairs=pairs, observed=observed):
            return match([table[y] - table[x] for x, y in pairs], observed)

        out[name] = {
            "ordered_assignment_predictions_sha256": sha256(
                json.dumps(data, separators=(",", ":")).encode()
            ).hexdigest(),
            "trials": len(bank),
            "predicted_in_weak_units": show(Counter(prediction)),
            "receiver_errors": match(prediction, observed),
            "facing_errors": match(prediction, peer),
            "changed_colour_errors": {
                str(x): errors(alternate(x)) for x in (0, F(1, 6), 1)
            },
            "biased_reference_errors": errors(
                [
                    int(i == complement[0]) if i in complement else q
                    for i, q in enumerate(score)
                ]
            ),
            "rotated_predictions_errors": match(
                prediction[1:] + prediction[:1], observed
            ),
        }
    return {
        "run": RUN,
        "manifest_sha256": MANIFEST,
        "weak_unit_raw": unit,
        "strict_calibration": show(weak),
        "results": out,
    }


def singlet_marginal():
    # Trace five tips of the supplied alternating singlet. Keep off-diagonal
    # entries to test whether a single TIP actually supplies an unbiased reference.
    eps = np.zeros((3, 3, 3), dtype=int)
    for i, j, k in permutations(range(3)):
        eps[i, j, k] = 1 if (j - i) % 3 == 1 else -1
    word = np.einsum("abc,ade,bfg,chi->defghi", eps, eps, eps, eps)
    norm = int(np.vdot(word, word))
    marginals = []
    for t in range(6):
        m = np.moveaxis(word, t, 0).reshape(3, -1)
        rho = m @ m.T
        require(
            np.array_equal(3 * rho, norm * np.eye(3, dtype=int)), "Biased reference"
        )
        marginals.append(rho.tolist())
    within, between = [F(int(np.vdot(word, word.swapaxes(0, j))), norm) for j in (1, 2)]
    require((within, between) == (-1, 0), "Correlated reference control")
    return {
        "norm": norm,
        "single_numerators": marginals,
        "same_source_swap_moment_inside_pair": str(within),
        "same_source_swap_moment_across_pairs": str(between),
    }


def cuts(folder, score, complement, scale, marginal):
    graph = enrollment(folder)
    packings = json.loads((REC / "readings.json").read_bytes())["packings"]
    native = json.loads((REC / "native-detector.json").read_bytes())
    require(native["level1_manifest_sha256"] == MANIFESTS["level1"], "Different graph")
    out = {}
    # Expectation of the raw fringe on two independent identical preparations.
    rho = np.array(marginal["single_numerators"][0], dtype=int)
    tip = F(int(np.trace(rho @ rho)), marginal["norm"] ** 2)
    require(all(score[i] == tip for i in complement), "Singlet and uniform comparison")
    for label, pack in packings.items():
        results = {}
        squares = {}
        for kind, cases in pack["comparisons"].items():
            key = (
                "neutral" if kind == "neutral" else str(min(pack["vacant_spectators"]))
            )
            prep = cases[key]["star_envelopes"]["joined"]
            run = native["sources"][label][kind]
            odd = run["odd_port_comparisons"]
            pairs = sorted(
                sorted(x["owners"]) for x in odd if F(x["odd_probability"]) == 1
            )
            require(
                len(odd) == 15
                and len(pairs) == 3
                and len({i for pair in pairs for i in pair}) == 6,
                "Matching",
            )
            predictions = {}
            for a, b in pairs:
                (centre,) = set(graph[a]).intersection(graph[b])
                require(centre in pack["centres"], "Unrecognised common owner")
                centre_stock = 0 if centre in prep["missing_weaks"] else 5
                predictions[centre] = 2 * tip + score[centre_stock]
            observed = dict(
                zip(
                    run["mother_observers"],
                    (F(d, scale) for d in run["raw_facing_cut_sums"]),
                    strict=True,
                )
            )
            require(predictions == observed, "Failure on the same three cuts")
            values = list(predictions.values())
            squares[kind] = sum(q * q for q in values)
            results[kind] = {
                "recovered_pairs": pairs,
                "predicted_by_common_owner": {
                    str(k): str(v) for k, v in predictions.items()
                },
                "facing_check_by_common_owner": {
                    str(k): str(v) for k, v in observed.items()
                },
                "sum": str(sum(values)),
                "sum_of_squares": str(squares[kind]),
                "distinct_orderings": len(set(permutations(values))),
                "matching_orderings": sum(
                    seq == tuple(observed[i] for i in predictions)
                    for seq in set(permutations(values))
                ),
            }
        n, p = squares["neutral"], squares["charged_by_external_lower"]
        inferred = (1 + p - n) / 4
        require(tip == inferred, "Signed squared-strength contrast")
        alias = F(1, 2) - inferred
        u, d = 2 * alias, 2 * alias - 1
        require(
            (u * u + 2 * d * d, 2 * u * u + d * d) == (p, n) and p != n,
            "Mean-only alias",
        )
        out[label] = {
            "sources": results,
            "mean_square_per_region": str((n + p) / 6),
            "individual_tip_from_two_moments": str(inferred),
            "other_tip_with_same_overall_mean": str(alias),
        }
    return {"level1_manifest_sha256": MANIFESTS["level1"], "packings": out}


def run(folder, ldc):
    command = ["node", str(HERE / "instrument.mjs")]
    result = json.loads(subprocess.check_output(command + ([str(ldc)] if ldc else [])))
    score = [F(v, result["weak_scale"]) for v in result["including_weak_exterior"]]
    comp = result["complement"]
    data = archive(folder / RUN, score, comp)
    marginal = singlet_marginal()
    regional = cuts(folder, score, comp, data["weak_unit_raw"], marginal)
    return {
        "release": RELEASE,
        "instrument": result,
        "independent_copy_reference": marginal,
        "level202": data,
        "regional": regional,
    }


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, required=True)
    cli.add_argument("--ldc", type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    record = run(args.archive, args.ldc)
    dest = HERE / "comparison.json"
    if args.write:
        dest.write_text(json.dumps(record, indent=2) + "\n")
    else:
        require(record == json.loads(dest.read_bytes()), "Changed exchange comparison")
    print(record["level202"]["results"])
