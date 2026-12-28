"""Score all twelve preparations per shutter mask and verify exact dimension witnesses."""

from collections import deque
from fractions import Fraction as F
import gzip
from itertools import combinations, product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
ORIGINAL = HERE.parents[1] / "angular_aperture"
decode = runpy.run_path(str(ORIGINAL / "read.py"))["decode"]


def load(file):
    with gzip.open(file, "rt") as f:
        return json.load(f)


def trail(words, rosters):
    sent, received = decode(words, rosters)
    assert sent.pop(167) == [160]
    assert received[160] in ([167], [417, 167])
    hit = received[160] == [417, 167]
    assert words["160"] == ("0403" if hit else "03")
    queues = {u: deque(moves) for u, moves in sent.items()}
    path = [1940]
    while queues.get(path[-1]):
        path.append(queues[path[-1]].popleft())
    assert not any(queues.values())
    return path, hit


def score():
    archive = load(ORIGINAL / "books.json.gz")
    old_masks = {k: sum(1 << i for i in ids) for k, ids in archive["apertures"].items()}
    books = load(HERE / "books.json.gz")
    for key, row in archive["books"].items():
        name, setting = key.rsplit("/", 1)
        indexed = f"{name}/{old_masks[setting]}"
        assert indexed not in books
        books[indexed] = row
    openings = sorted({int(k.rsplit("/", 1)[1]) for k in books})
    assert len(openings) == 25 and len(books) == 325
    shutters, rosters = archive["shutters"], archive["rosters"]
    assert shutters == [1943, 1992, 2011, 2030, 2019, 1930]
    counts = {m: 0 for m in openings}
    for j, sense in product(range(6), (-1, 1)):
        key = f"{j}/{sense}/"
        reference, hit = trail(books[key + "63"], rosters)
        assert hit and reference[:2] == [1940, 2035] and reference[-2:] == [417, 160]
        assert [u for u in reference if u in shutters] == [shutters[j]]
        for m in openings:
            path, hit = trail(books[key + str(m)], rosters)
            assert hit == bool(m & (1 << j))
            expected = (
                reference if hit else reference[: reference.index(shutters[j]) + 1]
            )
            assert path == expected
            counts[m] += int(hit)
    for m in openings:
        assert trail(books[f"dark/{m}"], rosters) == ([1940], False)
    return counts


def witness(counts):
    probs = {m: F(n, 12) for m, n in counts.items()}
    q = F(1, 6)
    singles = [probs[1 << i] for i in range(6)]
    assert singles == [q] * 6
    calibration = [(i, j) for i, j in combinations(range(5), 2) if (i, j) != (3, 4)]
    assert all(probs[1 << i | 1 << j] == 2 * q for i, j in calibration)
    # The fourth and fifth vectors lie on the same one-dimensional line after
    # the three real-orthogonal calibration vectors have occupied R^3 in R^4.
    held = 1 << 3 | 1 << 4
    forecasts = {2 * q + sgn * 2 * q for sgn in (-1, 1)}
    assert {probs[0], probs[63 ^ held]} == forecasts == {0, F(2, 3)}
    assert probs[held] == F(1, 3) and probs[held] not in forecasts
    gram = [
        [
            q if i == j else (probs[1 << i | 1 << j] - singles[i] - singles[j]) / 2
            for j in range(6)
        ]
        for i in range(6)
    ]
    assert gram == [[q * int(i == j) for j in range(6)] for i in range(6)]
    assert all(v == m.bit_count() * q for m, v in probs.items())
    # The diagonal Gram has six equal positive eigenvalues. A rank-four
    # positive component attains the trace bound by keeping the first four.
    assert 4 * q == F(2, 3)
    for m, v in probs.items():
        assert (
            F(2, 3) * F((m & 15).bit_count(), 4) + F(1, 3) * F((m & 48).bit_count(), 2)
            == v
        )
    # Common passive detector: equal singles turn (sum sqrt(P_i))² into 36q.
    assert 36 * q == 6 and q - F(2, 36) == F(1, 9)
    eps = F(1, 10)
    assert 1 - 6 * eps**2 / (1 - 2 * eps) == F(37, 40)
    print("Six single-mouth exposures each give 2/12; every pair gives 4/12.")
    print(
        "Held 2030+2019 gives 4/12; calibrated two-polarization tuple predicts 0/12 or 8/12."
    )
    print(
        "Real Gram rank 6; fixed-tuple trace share ≤ 2/3; common passive accepted dimension ≥ 6."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    witness(score())
