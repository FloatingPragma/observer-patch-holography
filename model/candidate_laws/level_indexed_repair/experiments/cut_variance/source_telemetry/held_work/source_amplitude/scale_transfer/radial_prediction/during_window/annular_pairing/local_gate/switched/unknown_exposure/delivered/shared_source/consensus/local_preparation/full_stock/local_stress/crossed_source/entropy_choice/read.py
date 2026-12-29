"""Compare common and paired record entropies on the same funded trials."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
gates = run_path(str(HERE.parent / "read.py"))
local = gates["STRESS"]
stock = gates["STOCK"]
bounds = run_path(str(HERE.parents[1] / "capacity.py"))


def cell_counts(cells, counts):
    return [sum(counts[m] for m in cell) for cell in cells]


def entropy_interval(counts):
    lower = upper = Q(0)
    for n in counts:
        probability = Q(n, sum(counts))
        lo, hi = bounds["log_enclosure"](1 / probability, terms=128)
        lower += probability * lo
        upper += probability * hi
    return lower, upper


def change_interval(before, after):
    assert sum(before) == sum(after) and min(before + after) > 0
    # For the same total N, exp(N (H_after - H_before)) is an exact rational.
    ratio = Q(prod(n**n for n in before), prod(n**n for n in after))
    lo, hi = bounds["sub"](entropy_interval(after), entropy_interval(before))
    assert (
        (ratio > 1 and lo > 0)
        or (ratio < 1 and hi < 0)
        or (ratio == 1 and lo <= 0 <= hi)
    )
    return bounds["show"]((lo, hi), 10**12)


def cohorts(arm, enrolled, k):
    home = local["menu"](arm)
    membership = enrolled["donorAdmissions"]
    counts = {}
    for sign, name in ((-1, "minus"), (0, "reference"), (1, "plus")):
        donor_two = {
            g: k * n + sign * local["MATCH"].get(g, 0) for g, n in local["BASE"].items()
        }
        crossed = [
            k * n + sign * d
            for n, d in zip(gates["BASE"], gates["CHANGE"], strict=True)
        ]
        assert min(donor_two.values()) > 0 and min(crossed) > 0
        assert 16 * (sum(donor_two.values()) + sum(crossed)) == 416 * k
        counts[name] = [
            a + b
            for a, b in zip(
                local["vector"](home, donor_two),
                gates["counts"](membership, crossed),
                strict=True,
            )
        ]
        assert sum(counts[name]) == 96 * k
    ref = counts["reference"]
    shift = [v - u for u, v in zip(ref, counts["plus"], strict=True)]
    assert (
        counts["minus"] == [u - d for u, d in zip(ref, shift, strict=True)]
        and local["marginals"](shift) == [0] * 4
    )
    f = local["vector"](home, local["MATCH"])
    g = enrolled["secondProgramme"]["perUnitT"]["originalPlacementCountChanges"]
    assert shift == [a + b for a, b in zip(f, g, strict=True)]
    return counts, {
        "first": f,
        "second": g,
        "sum": shift,
        "twelveAndSeven": [12 * a + 7 * b for a, b in zip(f, g, strict=True)],
    }


def run():
    # The parent independently verifies funded admission, common registry, and two flux meters.
    exposure = gates["run"]()
    pair_ids = json.loads((HERE.parent / "common-books.json").read_text())
    report = {}
    for arm in ("baseline", "annulus"):
        pairs = [tuple(pair_ids[f"{arm}/{m}"]) for m in range(16)]
        paired = stock["blocks"](pairs)
        common = stock["COMMON"](pairs)
        assert sorted(common) == sorted(exposure[arm]["recordsAtSharedEndpoints"])
        counts, directions = cohorts(arm, exposure[arm], 5)
        reference = counts["reference"]
        p = [Q(n, sum(reference)) for n in reference]
        # A common label has as many completions as distinct pairs inside that cell.
        for cell in common:
            number = len({pairs[m] for m in cell})
            assert sum(p[m] for m in cell) == Q(number, 8)
        assert sorted(cell_counts(paired, reference)) == [
            45,
            45,
            60,
            60,
            60,
            60,
            60,
            90,
        ]
        readers = {}
        for name, cells in (("common", common), ("paired", paired)):
            totals = {side: cell_counts(cells, v) for side, v in counts.items()}
            slopes = {
                s: list(map(int, stock["entropy_derivative"](cells, p, d)))
                for s, d in directions.items()
            }
            changes = {
                s: change_interval(totals["reference"], totals[s])
                for s in ("minus", "plus")
            }
            readers[name] = dict(
                cells=cells,
                counts=totals,
                entropyChangesNats=changes,
                slopesLn2Ln3=slopes,
            )
        assert readers["paired"]["slopesLn2Ln3"] == {
            "first": [6, -4],
            "second": [4, 0],
            "sum": [10, -4],
            "twelveAndSeven": [100, -48],
        }
        assert readers["common"]["slopesLn2Ln3"]["sum"] == (
            [0, -4] if arm == "baseline" else [8, -4]
        )
        if arm == "baseline":
            assert readers["common"]["entropyChangesNats"]["minus"][0] > 0.00897126
            assert readers["paired"]["entropyChangesNats"]["plus"][0] > 0.00410473
        report[arm] = readers
    assert report["baseline"]["paired"] == report["annulus"]["paired"]
    return report


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    encoded = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    output = HERE / "readings.json"
    if opts.record:
        output.write_text(encoded)
    assert output.read_text() == encoded
    print(
        "Two source registers and a finite sign reversal checked on the same funded cohorts."
    )
