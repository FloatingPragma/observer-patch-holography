"""Read the two funded-source gates together, then predict both entropy changes."""

from argparse import ArgumentParser
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FULL = HERE.parents[1]
OLD = run_path(str(FULL.parent / "read.py"))
STOCK = run_path(str(FULL / "read.py"))
STRESS = run_path(str(HERE.parent / "read.py"))
QUAD = run_path(str(FULL / "source_quadrature/read.py"))
ZERO = ("peer-stamp", "fifth-receipt", "remainder")
TWO = ("twelve", "eleven-other", "thirteen", "eleven-first")
BASE = (1, 1, 1, 3, 1, 5, 3)
CHANGE = (-4, 4, 0, 0, 1, 0, -1)


def load(path):
    with gzip.open(path, "rt") as fh:
        return json.load(fh)


def fired(row):
    return len(row["herald"]["sourcesAt4"]) == 3


def counts(membership, sweeps):
    return [
        sum(
            n
            for n, gate in zip(sweeps, ZERO + TWO, strict=True)
            if m in membership[gate]
        )
        for m in range(16)
    ]


def individual_counts(flags, weights):
    return [
        sum(w * b for w, b in zip(weights, one, strict=True))
        for one in zip(*flags, strict=True)
    ]


def collected(arm, fresh, old_zero, old_two, common):
    membership = {gate: [] for gate in ZERO + TWO}
    zero_labels, two_labels, original_labels = [], [], []
    by_word = {}
    for m in range(16):
        z_active, b_active = [], []
        for gate in ZERO:
            row = fresh[f"{arm}/{m}/{gate}"]
            word = bytes.fromhex(row["priorLocalWord"])
            label = "remainder"
            if len(word) == 15:
                if (word[4] & 7) == 4:
                    label = "fifth-receipt"
                elif row["sixthForeignCredit"] == 1893:
                    label = "peer-stamp"
            assert fired(row) == row["immediate"] == (label == gate)
            assert row["interruptedHerald"] is None
            policy = "all" if fired(row) else "none"
            original = old_zero[f"{arm}/{m}/{policy}"]
            OLD["check_trial"](original, arm, policy)
            assert row.keys() == original.keys() | {"sixthForeignCredit"}
            assert all(
                v == original[key]
                for key, v in row.items()
                if key
                not in ("sixthForeignCredit", "prefixClasses", "interruptedHerald")
            )
            if fired(row):
                z_active.append(row)
                membership[gate].append(m)
                by_word.setdefault((word, row["priorCredit"]), []).append(
                    (m, row["sixthForeignCredit"], gate)
                )
        for gate in TWO:
            row = old_two[f"{arm}/{m}/{gate}"]
            assert fired(row) == STOCK["check_gate"](row, gate, arm)
            if fired(row):
                b_active.append(row)
                membership[gate].append(m)
        [z], [b] = z_active, b_active
        for name_zero, name_two in (
            ("frame", "frame43"),
            ("paid", "paid43"),
            ("at4", "work4"),
            ("herald", "herald"),
            ("earlyCatch", "earlyCatch"),
            ("lateCatch", "lateCatch"),
        ):
            assert z[name_zero] == b[name_two]
        zero_labels.append(z["prefixClasses"])
        two_labels.append(b["prefixClasses"])
        original_labels.append(old_zero[f"{arm}/{m}/all"]["prefixClasses"])
    assert membership["peer-stamp"] == [8] and membership["fifth-receipt"] == [12]
    [ambiguous_word] = [
        group for group in by_word.values() if any(m == 8 for m, _, _ in group)
    ]
    assert ambiguous_word == [
        (2, 1892, "remainder"),
        (6, 1892, "remainder"),
        (8, 1893, "peer-stamp"),
        (10, 1892, "remainder"),
        (14, 1892, "remainder"),
    ]
    # Local numeric identifiers use separate registers in the old acquisitions.
    # The paired native replay tests equality in a single full-book register.
    common_pairs = [common[f"{arm}/{m}"] for m in range(16)]
    for h in (0, 1):
        reference = STOCK["blocks"]([v[h] for v in common_pairs])
        for samples in (zero_labels, two_labels, original_labels):
            assert STOCK["blocks"]([v[h] for v in samples]) == reference
    return membership, STOCK["COMMON"](common_pairs)


def run():
    fresh = load(HERE / "receipts.json.gz")
    old_zero = load(FULL.parent / "gate-books.json.gz")
    old_two = load(FULL / "gate-books.json.gz")
    common = json.loads((HERE / "common-books.json").read_text())
    flags, _, blocks, _, paid_cuts, _ = QUAD["observed"]()
    assert len(fresh) == 96 and len(common) == 32
    result = {}
    for arm in ("baseline", "annulus"):
        membership, cells = collected(arm, fresh, old_zero, old_two, common)
        assert sorted(cells) == sorted(blocks[arm])
        cells = blocks[
            arm
        ]  # Common outcome order of the independently measured paid cuts.
        centre, shift = counts(membership, BASE), counts(membership, CHANGE)
        original = [
            next(STOCK["GATES"][g] for g in TWO if m in membership[g])
            for m in range(16)
        ]
        assert centre == [2 * v for v in original]
        assert shift == [0, 0, 1, 1, 0, 0, -1, -1, -4, 0, 1, 1, 4, 0, -1, -1]
        assert (
            sum(centre) == 64
            and sum(shift) == 0
            and individual_counts(flags, shift) == [0] * 4
        )
        probabilities = [F(n, 64) for n in centre]
        reference_variances = [
            QUAD["covariance"](v, v, probabilities) for v in paid_cuts.values()
        ]
        forecast = [
            sum(w * v * v for w, v in zip(shift, vs, strict=True))
            for vs in paid_cuts.values()
        ]
        assert forecast == [-8, 0]
        entropy = STOCK["entropy_derivative"](cells, probabilities, shift)
        assert entropy == ((0, 0) if arm == "baseline" else (4, 0))
        sample = {}
        for k in (5, 29, 113):
            for sign, name in ((-1, "minus"), (0, "reference"), (1, "plus")):
                sweeps = [k * n + sign * dn for n, dn in zip(BASE, CHANGE, strict=True)]
                assert min(sweeps) > 0 and 16 * sum(sweeps) == 240 * k
                measured = counts(membership, sweeps)
                assert sum(measured) == 64 * k and measured == [
                    k * n + sign * d for n, d in zip(centre, shift, strict=True)
                ]
                assert individual_counts(flags, measured) == individual_counts(
                    flags, [k * n for n in centre]
                )
                p = [F(n, 64 * k) for n in measured]
                for vs, v0, dv in zip(
                    paid_cuts.values(), reference_variances, forecast, strict=True
                ):
                    assert QUAD["covariance"](vs, vs, p) == v0 + F(sign * dv, 64 * k)
                if k == 5:
                    sample[name] = [sum(measured[m] for m in cell) for cell in cells]
        # Combine one complete block of each acquisition and compare both signs.
        prior_home = STRESS["menu"](arm)
        first = STRESS["vector"](prior_home, STRESS["MATCH"])
        mix = [12 * a + 7 * b for a, b in zip(first, shift, strict=True)]
        for sign in (-1, 1):
            first_sweeps = {
                g: 29 * n + sign * 12 * STRESS["MATCH"].get(g, 0)
                for g, n in STRESS["BASE"].items()
            }
            second_sweeps = [
                29 * n + sign * 7 * d for n, d in zip(BASE, CHANGE, strict=True)
            ]
            assert min(first_sweeps.values()) > 0 and min(second_sweeps) > 0
            a = STRESS["vector"](prior_home, first_sweeps)
            b = counts(membership, second_sweeps)
            assert 16 * (sum(first_sweeps.values()) + sum(second_sweeps)) == 416 * 29
            assert sum(a) + sum(b) == 96 * 29
            assert [x + y for x, y in zip(a, b, strict=True)] == [
                87 * n + sign * d for n, d in zip(original, mix, strict=True)
            ]
        assert individual_counts(flags, mix) == [0] * 4
        mix_entropy = STOCK["entropy_derivative"](cells, probabilities, mix)
        assert mix_entropy == ((0, -48) if arm == "baseline" else (76, -48))
        mix_variances = [
            sum(w * v * v for w, v in zip(mix, vs, strict=True))
            for vs in paid_cuts.values()
        ]
        assert mix_variances == [-56, -96]
        result[arm] = {
            "donorAdmissions": membership,
            "recordsAtSharedEndpoints": cells,
            "secondProgramme": {
                "attemptsAtK5": 1200,
                "earlyAtK5": 320,
                "singleGrantCountsAtK5": individual_counts(
                    flags, [5 * n for n in centre]
                ),
                "countsByCommonCellAtK5": sample,
                "perUnitT": {
                    "annulusOrBaselineEntropyLn2Ln3": list(map(int, entropy)),
                    "regionalVarianceChanges": forecast,
                    "originalPlacementCountChanges": shift,
                },
            },
            "combinedProgramme": {
                "perUnitT": {
                    "annulusOrBaselineEntropyLn2Ln3": list(map(int, mix_entropy)),
                    "regionalVarianceChanges": mix_variances,
                },
                "earlyAtK29": 96 * 29,
                "attemptsAtK29": 416 * 29,
            },
        }
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    encoded = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(encoded)
    assert path.read_text() == encoded
    print(
        "Verified crossed local gates, common observer books, paid-source predictions and the held combined intervention."
    )
