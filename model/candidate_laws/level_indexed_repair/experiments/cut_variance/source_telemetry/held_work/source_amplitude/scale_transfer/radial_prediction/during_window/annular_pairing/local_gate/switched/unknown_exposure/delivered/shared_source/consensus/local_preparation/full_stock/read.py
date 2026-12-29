"""Verify the two observed shared margins and their held physical perturbations."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
COMMON = run_path(str(HERE.parent / "read.py"))["common_cells"]
# A separate gate is mounted for each local classification. These weights
# are the designed reference, from the earlier measured annular joint menu.
GATES = {"twelve": 2, "eleven-other": 1, "thirteen": 3, "eleven-first": 2}


def blocks(labels):
    groups = defaultdict(list)
    for m, item in enumerate(labels):
        groups[item].append(m)
    return sorted(groups.values())


def check_gate(row, gate, arm):
    prior = bytes.fromhex(row["priorAt2"])
    heard = sum(w & 7 >= 3 for w in prior)
    assert heard in (11, 12, 13)
    if heard == 11:
        label = "eleven-first" if prior[4] & 7 == 3 else "eleven-other"
    else:
        label = "twelve" if heard == 12 else "thirteen"
    admit = label == gate
    assert row["extraHeld"] == int(not admit)
    assert row["ticket"][0] == 2 and row["ticket"][2] > 0
    assert row["earlyCatch"] == (6 if arm == "baseline" else 7) - int(not admit)
    assert row["earlyCatch"] + row["lateCatch"] == 12
    window = row["frame43"][1] - row["frame43"][0]
    assert window == 520 + row["earlyCatch"] and row["paid43"] == window + 23
    assert row["herald"]["sourcesAt4"] == [13] * (1 + int(admit)) + [15]
    return admit


def census(rows, k, direction):
    # A whole uniform 16-setting sweep gets a single gate. No decision
    # about the release of an individual trial uses its preparation index.
    counts = Counter()
    attempts = 0
    for gate, stock in GATES.items():
        sweeps = k * stock + direction * (3 if gate == "twelve" else -1)
        assert sweeps > 0
        attempts += 16 * sweeps
        for m, records in enumerate(rows):
            if len(records[gate]["herald"]["sourcesAt4"]) == 3:
                counts[m] += sweeps
    assert attempts == 128 * k and counts.total() == 32 * k
    return counts


def log_pair(value):
    a, b = value.numerator, value.denominator
    exponents = []
    for p in (2, 3):
        count = 0
        while a % p == 0:
            a //= p
            count += 1
        while b % p == 0:
            b //= p
            count -= 1
        exponents.append(count)
    assert a == b == 1
    return exponents


def entropy_derivative(cells, probabilities, tangent):
    slope = [Q(), Q()]
    for c in cells:
        value = sum(probabilities[m] for m in c)
        change = sum(tangent[m] for m in c)
        for i, power in enumerate(log_pair(value)):
            slope[i] -= power * change
    return tuple(slope)


def pooled_preparation():
    """Test which placement weights the early donors could choose from their pooled books."""
    native = json.loads((HERE / "donor-prefixes.json").read_text())
    groups = native["jointClasses"]
    assert [8, 9] in groups and [13] in groups
    arms = [set(s["early"]) for s in native["sourceSchedules"].values()]
    assert arms[0] == arms[1] == {0, 2, 26, 30, 62}
    signatures = []
    for h in sorted(arms[0]):
        local = native["donors"][str(h)]["localClasses"]
        signatures.append({m: i for i, cell in enumerate(local) for m in cell})
    books = [tuple(labels[m] for labels in signatures) for m in range(16)]
    assert books[9] == books[13]
    # An attainable assignment on this pooled partition demonstrates exactly
    # where positivity matters. It is a menu calculation, without a paid relay.
    weights = [
        Q(1, 8 * len(next(cell for cell in groups if m in cell))) for m in range(16)
    ]
    weights[8], weights[9] = 0, Q(1, 8)
    assert all(sum(weights[m] for m in cell) == Q(1, 8) for cell in groups)
    assert all(len({weights[m] for m in cell}) == 1 for cell in blocks(books))
    assert sum(weights) == 1 and weights[8] == 0


def run():
    pooled_preparation()
    books = json.loads(gzip.decompress((HERE / "gate-books.json.gz").read_bytes()))
    old = json.loads((HERE.parents[1] / "volume_variation/joint.json").read_text())
    assert len(books) == 128
    summary = {}
    for arm in ("baseline", "annulus"):
        rows = [{g: books[f"{arm}/{m}/{g}"] for g in GATES} for m in range(16)]
        admissions = []
        labels = []
        for by_gate in rows:
            yes = [g for g, rec in by_gate.items() if check_gate(rec, g, arm)]
            assert len(yes) == 1
            admitted = by_gate[yes[0]]
            labels.append(yes[0])
            admissions.append(tuple(admitted["prefixClasses"]))
            others = [r for g, r in by_gate.items() if g != yes[0]]
            assert others[0] == others[1] == others[2]
            assert admitted["grantAt2"] == others[0]["grantAt2"]
        assert set(Counter(labels).values()) == {4}
        pairs = blocks(admissions)
        cells = COMMON(admissions)
        old_labels = list(zip(old[arm]["4"], old[arm]["43"], strict=True))
        assert pairs == blocks(old_labels) and cells == COMMON(old_labels)
        if arm == "annulus":
            # Keep the cell order of the reported gate table.
            ordered = [
                [m for m, label in enumerate(labels) if label == gate] for gate in GATES
            ]
            assert sorted(ordered) == cells
            cells = ordered
        rare = {m for m, g in enumerate(labels) if g == "twelve"}
        assert set(cells[0]) == rare
        d = [sum(set(p).issubset(c) for p in pairs) for c in cells]
        tangent = [Q(1, 4) if m in rare else Q(-1, 12) for m in range(16)]
        sample = {}
        for k in (2, 3, 9, 23):
            centre = census(rows, k, 0)
            p = [Q(centre[m], 32 * k) for m in range(16)]
            assert all(
                sum(p[m] for m in c) == Q(stock, 8)
                for c, stock in zip(cells, d, strict=True)
            )
            for direction, name in ((-1, "lower"), (0, "full"), (1, "higher")):
                count = census(rows, k, direction)
                offset = Q(3 * direction, 8 * k)
                assert all(
                    Q(count[m], 32 * k) == p[m] + offset * tangent[m] for m in range(16)
                )
                if k == 2:
                    sample[name] = {
                        "attempts": 128 * k,
                        "admissions": count.total(),
                        "rareFraction": str(sum(Q(count[m], 32 * k) for m in rare)),
                        "sharedCellCounts": [sum(count[m] for m in c) for c in cells],
                    }
        joint = [sum(p[m] for m in c) for c in pairs]
        assert sorted(32 * v for v in joint) == [3, 3, 4, 4, 4, 4, 4, 6]
        deficit = [sum(v * log_pair(8 * v)[i] for v in joint) for i in (0, 1)]
        assert deficit == [Q(-9, 16), Q(3, 8)]
        ds = entropy_derivative(cells, p, tangent)
        assert ds == ((0, 1) if arm == "baseline" else (Q(-2, 3), Q(1, 3)))
        dj = entropy_derivative(pairs, p, tangent)
        assert dj == (Q(-1, 2), Q(1, 3))
        summary[arm] = {
            "gateMembership": {
                g: [m for m in range(16) if labels[m] == g] for g in GATES
            },
            "sharedCells": cells,
            "jointCompletionCounts": d,
            "acceptedFullJointCountsPer32": sorted(int(32 * v) for v in joint),
            "sharedEntropyDerivativeLn2Ln3": list(map(str, ds)),
            "jointEntropyDerivativeLn2Ln3": list(map(str, dj)),
            "twoUnitExample": sample,
        }
    return summary


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    text = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    out = HERE / "readings.json"
    if args.record:
        out.write_text(text)
    assert out.read_text() == text
    print(
        "Verified simultaneous full shared stocks, matched doses and the eight joint probabilities."
    )
