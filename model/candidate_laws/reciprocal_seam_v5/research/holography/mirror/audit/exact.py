"""Integer Heisenberg audit of the v5 five-station central occupation instrument."""

import argparse
import json
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

import numpy as np
from flint import fmpz_mat

RESULT = Path(__file__).with_name("ranks.json")
PERIOD = (8, 4, 2, 1)  # backwards through the ordered contact list
MODES = {
    "split": (24, 25, 25),
    "one": (13, 14, 16),
    "merged": (29, 30, 33),
    "at_most_two": (48, 49, 52),
    "empty": (56, 57, 60),
}


def allowed(mode):
    """Coordinates of the unnormalized Hermitian input blocks."""

    def code(b):
        if mode == "full":
            return b.bit_count()
        if b & 4:
            return -1
        l, r = (b & 3).bit_count(), (b & 24).bit_count()
        if mode == "empty":
            return l + r
        if mode == "at_most_two":
            return l + r if l + r <= 2 else -1
        if mode == "one":
            return l + r if l + r == 1 else -1
        if l >= 2 or r >= 2:
            return -1
        if mode not in {"split", "merged"}:
            raise ValueError(mode)
        return (l, r) if mode == "split" else l + r

    states = [b for b in range(32) if code(b) != -1]
    pairs = [(b, c) for b, c in combinations(states, 2) if code(b) == code(c)]
    return states, pairs


def matrix(record, mode):
    states, pairs = allowed(mode)
    return fmpz_mat(
        [
            [int(R[i, i]) for i in states]
            + [int(X[i, j]) for X in (R, I) for i, j in pairs]
            for R, I in record
        ]
    )


def contact(effect, b):
    """Pull an effect back by one exchange. Omit the common 1/2 row factor."""
    s = [i if (i // b) % 4 in (0, 3) else i ^ (3 * b) for i in range(32)]
    R, I = effect
    return R + R[s, :][:, s] + I[s, :] - I[:, s], I + I[s, :][:, s] + R[:, s] - R[s, :]


def records(n, terminal=()):
    """The unit effect and C occupation at 0..n returns plus any final partial period."""
    R = np.diag([int(bool(i & 4)) for i in range(32)]).astype(object)
    effect = R, np.zeros_like(R)
    read = [(np.eye(32, dtype=object), effect[1])]
    for stage in range(n + 1):
        for b in terminal if not stage else PERIOD:
            effect = contact(effect, b)
        read.append(effect)
    return read


def controls(read):
    """Verify closure under all four contact pullbacks before compressing to the input."""
    # A short prefix limits numerator sizes. Grow by one contact at a time.
    layers = [read[:13]]
    sizes = []
    for _ in range(3):
        current = layers[-1]
        sizes.append(matrix(current, "full").rank())
        layers.append(current + [contact(x, b) for b in PERIOD for x in current])
    # Equality makes the full row space invariant under every possible additional contact.
    sizes.append(matrix(layers[-1], "full").rank())
    assert sizes == [13, 59, 89, 89]
    assert matrix(layers[-2], "empty").rank() == 60
    return sizes


def pair(effect, i, j, steps, sign=-1):
    """C probability for (|i> + sign |j>)/sqrt(2)."""
    R, _ = effect
    return F(R[i, i] + R[j, j] + sign * 2 * R[i, j], 2 ** (steps + 1))


def audit():
    read = records(77)
    # Includes all five-site number-preserving blocks. This proves saturation before restriction.
    assert matrix(read[:-1], "full").rank() == matrix(read, "full").rank() == 78
    partial = records(77, terminal=(2, 1))
    assert matrix(partial[:-1], "full").rank() == matrix(partial, "full").rank() == 78
    prep = [contact(x, 1) for x in read[2:5]]
    result = {}
    for mode, (horizon, rank, extra) in MODES.items():
        all_rows = matrix(read, mode)
        assert matrix(read[: horizon + 2], mode).rank() == rank == all_rows.rank()
        assert matrix(read + prep, mode).rank() == extra
        assert matrix(read + partial, mode).rank() == rank
        result[mode] = {
            "dimension": all_rows.ncols(),
            "first_complete_stop": horizon,
            "central": rank,
            "central_including_partial": rank,
            "central_and_three_prepulses": extra,
        }
    assert matrix(read[:31] + prep, "merged").rank() == 33
    assert matrix(read[:58] + prep, "empty").rank() == 60
    assert matrix(read[:26], "merged").rank() == 25
    assert all(
        pair(x, 1, 8, 4 * n) == pair(x, 2, 16, 4 * n) for n, x in enumerate(read[1:])
    )
    witness = {
        "ordinary": [str(pair(read[2], i, j, 4)) for i, j in [(1, 8), (2, 16)]],
        "one_left_contact_first": [
            str(pair(prep[0], i, j, 5)) for i, j in [(1, 8), (2, 16)]
        ],
        "opposite_phase_on_first": str(pair(read[2], 1, 8, 4, +1)),
    }
    assert witness == {
        "ordinary": ["1/16", "1/16"],
        "one_left_contact_first": ["1/8", "0"],
        "opposite_phase_on_first": "9/16",
    }
    return {
        "fixed_full_span": 78,
        "controlled_full_growth": controls(read),
        "dimensions_including_normalization": result,
        "witness_at_one": witness,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    text = json.dumps(audit(), indent=2) + "\n"
    if cli.parse_args().check:
        assert RESULT.read_text() == text
        print("Exact ranks, closure and launch witnesses agree.")
    else:
        print(text, end="")
