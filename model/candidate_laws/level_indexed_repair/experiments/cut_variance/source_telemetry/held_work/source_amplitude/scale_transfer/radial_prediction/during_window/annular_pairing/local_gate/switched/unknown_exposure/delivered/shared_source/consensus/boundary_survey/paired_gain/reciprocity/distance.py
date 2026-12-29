"""Test a gain-corrected, direct inverse-square reader on a reciprocal flight table."""

from argparse import ArgumentParser
from decimal import Decimal, localcontext
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def above(products, numerator=1, denominator=1):
    """Does the largest inferred distance product exceed numerator/denominator times the sum?"""
    x, y, z = sorted(products)
    # Denominators of the squared candidate products are x, y and z.
    surplus = denominator**2 * y * z - numerator**2 * x * (y + z)
    return surplus > 0 and surplus**2 > 4 * numerator**4 * x * x * y * z


def check(survey):
    base = run_path(str(survey / "limit.py"))
    _, sites, cuts, gates, *_ = next(
        v for v in base["survey"]["cases"]() if v[0] == "1500/0/baseline"
    )
    inside = cuts[8][0]
    single = {g for g in gates if len(set(sites[g]["near"]) & inside) == 1}
    period, counts = run_path(str(HERE / "read.py"))["reciprocal_kernel"](
        base["solve"], sites, inside, gates
    )
    violations, tested = [0, 0], [0, 0]
    witness = (45, 47, 51, 103)
    witness_p = None
    for groups in combinations(gates, 4):
        i, j, k, end = groups
        pairs = [
            counts[i, j] * counts[k, end],
            counts[i, k] * counts[j, end],
            counts[i, end] * counts[j, k],
        ]
        failed = above(pairs)
        tested[0] += 1
        violations[0] += failed
        if single.issuperset(groups):
            tested[1] += 1
            violations[1] += failed
        if groups == witness:
            witness_p = pairs
    assert tested == [91390, 8855] and violations == [52857, 3623]
    assert witness_p is not None
    assert above(witness_p, 1905762, 1000000) and not above(witness_p, 1905763, 1000000)
    with localcontext() as c:
        c.prec = 30
        a, b, d = sorted(1 / Decimal(v).sqrt() for v in witness_p)
        ratio = d / (a + b)
    return {
        "kernelColumnTurns": str(period),
        "tested": tested,
        "violations": violations,
        "assays": ["all mouths", "single inward door only"],
        "witness": list(witness),
        "witnessCountProducts": [str(p) for p in witness_p],
        "witnessRatio": str(ratio),
        "witnessIntervalMillionths": [1905762, 1905763],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--survey", type=Path, default=HERE.parents[1])
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    out = HERE / "distance.json"
    data = json.dumps(check(args.survey.resolve()), indent=2, sort_keys=True) + "\n"
    if args.record:
        out.write_text(data)
    assert out.read_text() == data
    print(
        "Checked every four-mouth Ptolemy inequality on the exact reciprocal first-exit table."
    )
