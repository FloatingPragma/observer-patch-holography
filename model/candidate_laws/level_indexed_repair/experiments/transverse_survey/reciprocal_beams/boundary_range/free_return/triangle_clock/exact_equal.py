"""Prove exact equality of the three unresolved parity means of maximal triangle area."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations
import json
from math import prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from max_area import enclose, inequalities, load, site_books  # noqa: E402
from perimeter import dot  # noqa: E402


def cone_contains(normals, target):
    """Find an exact nonnegative combination using at most three active normals."""
    for n in range(1, min(3, len(normals)) + 1):
        for basis in combinations(normals, n):
            matrix = [[normal[j] for normal in basis] + [target[j]] for j in range(3)]
            for col in range(n):
                pivot = next((i for i in range(col, 3) if matrix[i][col]), None)
                if pivot is None:
                    break
                matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
                pivot_row = [v / matrix[col][col] for v in matrix[col]]
                matrix[col] = pivot_row
                for i in range(3):
                    if i != col:
                        matrix[i] = [
                            v - matrix[i][col] * a for v, a in zip(matrix[i], pivot_row)
                        ]
            else:
                if all(matrix[i][-1] >= 0 for i in range(n)) and all(
                    matrix[i][-1] == 0 for i in range(n, 3)
                ):
                    return True
    return False


def rational_maximum(normals, witness):
    x = tuple(v.limit_denominator(100) for v in witness)
    if min(x) <= 0 or any(dot(m, x) > 1 for m in normals):
        return None
    active = [m for m in normals if dot(m, x) == 1]
    gradient = [1 / v + 1 / sum(x) for v in x]
    # A supporting plane bounds the sum of four AM-GM ratios by four.
    if cone_contains(active, gradient):
        return sum(x) * prod(x)
    return None


def box_for_maximum(rows, cert, witness):
    # enclose checks witness feasibility, nonnegative weights, and dual domination.
    enclose(rows, cert)
    bound = sum(Q(value) * rows[int(i)][1] for i, value in cert["weights"].items())
    low, high = Q(998, 1000), Q(1002, 1000)
    assert low < bound / 4 < high < bound
    # At an optimizer the four ratios have product >= 1 and sum <= bound.
    # Fixing one ratio v, AM-GM bounds their product by v*((bound-v)/3)^3.
    # This peaks at bound/4, hence every ratio is strictly between low and high.
    assert all(v * ((bound - v) / 3) ** 3 < 1 for v in (low, high))
    return tuple(v * low for v in witness), tuple(v * high for v in witness)


def verify():
    if not __debug__:
        raise RuntimeError("Run the proof verifier with assertions enabled (omit -O).")
    data = load(HERE / "triangle-readings.json.gz")
    certs = json.loads((HERE / "area-certificates.json").read_text())
    cases = [(1501, "jointPerimeter"), (1500, "acrossGrants"), (1501, "acrossGrants")]
    results = {}
    for seed, branch in cases:
        classes = defaultdict(list)
        for mask in range(16):
            tag = f"{seed}/{mask}"
            rows = inequalities(data[tag][branch])
            assert all(span > 0 and min(m) >= 0 for m, span in rows)
            normals = {tuple(Q(a, span) for a in m) for m, span in rows}
            cert = certs[f"{tag}/{branch}"]
            witness = tuple(map(Q, cert["witness"]))
            books = site_books(seed, mask)
            parity = (
                sum(books[h]["debit"] - books[h]["credit"] - 3 for h in (0, 2, 4, 6))
                % 2
            )
            square = rational_maximum(normals, witness)
            if square is not None:
                classes[("rational", square)].append((parity, None, None))
                continue
            box = box_for_maximum(rows, cert, witness)
            # Rounding proposes groups only. Every equality is checked on the full box below.
            key = ("box", tuple(round(v, 3) for v in witness))
            classes[key].append((parity, normals, box))
        counts = []
        for key, members in classes.items():
            parities = Counter(member[0] for member in members)
            assert parities[0] == parities[1] > 0
            if key[0] == "box":
                hi = tuple(max(box[1][j] for _, _, box in members) for j in range(3))
                # The common box [0,hi] contains every member's maximizer.
                # A discarded nonnegative normal holds everywhere in the box.
                faces = {
                    frozenset(m for m in normals if dot(m, hi) > 1)
                    for _, normals, _ in members
                }
                assert len(faces) == 1, (key, faces)
            counts.append((key[0], parities[0], parities[1]))
        assert sum(n for _, n, _ in counts) == 8
        results[f"{seed}/{branch}"] = counts
    return results


if __name__ == "__main__":
    for case, classes in verify().items():
        print(case, classes, "odd minus even = 0 exactly")
