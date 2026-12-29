"""Read three-input probabilities and test a separate source on the same openings."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import gzip
import json


FLIGHTS = (
    Path(__file__).resolve().parents[3]
    / "photon/static_response/mass_support/one_grant"
)
READER = run_path(str(FLIGHTS / "read.py"))


def matrix(counts, key):
    return [[counts[key, i, j] for i in range(3)] for j in range(3)]


def inspect(level):
    with gzip.open(FLIGHTS / f"level{level}.json.gz", "rt") as stream:
        data = json.load(stream)
    histories = [
        READER["book"](raw, data["chart"], data["ticks"])[0] for raw in data["books"]
    ]
    trees = READER["roots"]()
    counts = Counter()
    image_sizes = Counter()
    for h, hands in enumerate(trees):
        exits = []
        for src in range(6):
            ports = set()
            for schedule in data["runs"].values():
                hist = histories[schedule[6 * h + src]]
                _, path = READER["strand"](hist, hands, src)
                ports.add(path[-1] - 6)
            assert len(ports) == 1
            exits.append(ports.pop())
        # The fourth physical source's own catcher actually received a deposit.
        # Compare three other sources on independently restored identical openings.
        control = exits[3] == 3
        for source, dest in enumerate(exits[:3]):
            counts[control, source, dest % 3] += 1
        for offset in (0, 3):
            dests = [x % 3 for x in exits[offset : offset + 3]]
            image_sizes[offset, len(set(dests))] += 1
            for i, j in enumerate(dests):
                counts[str(offset), i, j] += 1

    assert (
        matrix(counts, "0")
        == matrix(counts, "3")
        == [[160, 80, 80], [80, 160, 80], [80, 80, 160]]
    )
    assert matrix(counts, True) == [[80, 48, 64], [32, 66, 22], [32, 30, 58]]
    assert matrix(counts, False) == [[80, 32, 16], [48, 94, 58], [48, 50, 102]]
    for offset in (0, 3):
        sizes = [image_sizes[offset, m] for m in (1, 2, 3)]
        assert sizes == [138, 156, 26]
        # Best uniform-input match for any opening-specific permutation/unitary.
        assert sum(n * m for m, n in enumerate(sizes, 1)) == 528
    return data["names"][3], data["names"][9]


def quartet():
    # Orthogonality of columns 0,1. The three complex terms sum to zero.
    # Their squared lengths are the products of the observed mode probabilities.
    a, b, c = F(1, 8), F(1, 8), F(1, 16)
    real = (c - a - b) / 2
    assert real == F(-3, 32)
    j_squared = a * b - real * real
    assert j_squared == F(7, 1024)
    # U has diagonal (-1+i sqrt(7))/4, off-diagonal 1/2.
    diag_real, diag_imag_sq, off = F(-1, 4), F(7, 16), F(1, 2)
    assert diag_real**2 + diag_imag_sq == F(1, 2)
    assert 2 * diag_real * off + off**2 == 0
    # Matched inverse analyser, two selected paths and a relative ±pi/2.
    assert (4**2) * j_squared == F(7, 64)


if __name__ == "__main__":
    assert __debug__
    for level in (1, 202):
        source, catcher = inspect(level)
        print(
            level,
            "independent control",
            source,
            "to",
            catcher,
            "gives 192/144 across the first row; 528/960 best individual matches.",
        )
    quartet()
    print(
        "Squared quartet 7/1024 for every single closed unitary interpretation "
        "of the pooled three-mode intensities."
    )
