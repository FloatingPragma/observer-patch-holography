"""Count successful recodings of three operators in two successive binary pairs."""

import json
from itertools import combinations
from pathlib import Path

from .operators import matrices, subsets


def feasible(families):
    # Exact backtracking. The occupied space contains at most 128 words.
    ordered = sorted(families, key=len)

    def extend(index, used):
        if index == 7:
            return True
        for m in ordered[index]:
            if m not in used and extend(index + 1, used | {m ^ u for u in used}):
                return True
        return False

    return extend(0, {0})


def count():
    # Reordering the three generators permutes the seven targets.
    triples = [p for p in combinations(range(1, 16), 3) if p[0] ^ p[1] != p[2]]
    assert len(triples) == 420
    targets = [subsets(t) for t in triples]
    spaces = list(set().union(*targets))
    options = dict(zip(spaces, matrices(4, spaces), strict=True))
    results = {}
    for k, kind in enumerate(("chronological", "one_bit", "verdict"), 1):
        present = independent = 0
        for groups in targets:
            families = [[m[0] for m in options[s] if m[k]] for s in groups]
            if all(families):
                present += 1
                independent += feasible(families)
        results[kind] = dict(
            ordered=6 * len(triples),
            each_target=6 * present,
            jointly_independent=6 * independent,
        )
    return results


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    record = count()
    print(record)
    path = (
        Path(__file__).resolve().parents[1] / "records" / "hierarchy" / "encodings.json"
    )
    path.write_text(json.dumps(record, indent=2) + "\n")
