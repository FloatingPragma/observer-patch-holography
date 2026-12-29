"""Predict and test recoil ratios from independent port and energy observations."""

from fractions import Fraction as F
import gzip
from itertools import combinations
import json
from math import factorial
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ORIGINAL = run_path(str(HERE.parents[1] / "read.py"))
LABELS = ("higher", "red", "level 6")
GAIN = 2**23 - 1
DT = F(1, 2048)
N = 8
ERROR = F(1, 2 * GAIN) + F(1, 10**11)
WEIGHTS = [
    F(2 * (-1) ** (j + 1) * factorial(N) ** 2, j * factorial(N - j) * factorial(N + j))
    for j in range(1, N + 1)
]
ENERGY_ERROR = sum(abs(a) for a in WEIGHTS) * ERROR / DT + F(
    factorial(N) ** 2, factorial(2 * N + 1)
) * 1280 ** (2 * N + 1) * DT ** (2 * N)


def observation(words):
    assert len(words) in (4, 20)
    c = F(words[0] - words[1] + words[2] - words[3], 2 * GAIN)
    coherence = (c - 2 * ERROR, c + 2 * ERROR)
    if len(words) == 4:
        return coherence, None
    change = [b - a for a, b in zip(words[4:12], words[12:], strict=True)]
    w = sum(a * v for a, v in zip(WEIGHTS, change, strict=True)) / (GAIN * DT)
    return coherence, (w - 2 * ENERGY_ERROR, w + 2 * ENERGY_ERROR)


def ratio(a, b):
    assert min(*a, *b) > 0
    return a[0] / b[1], a[1] / b[0]


def covers(wide, narrow):
    return wide[0] <= narrow[0] <= narrow[1] <= wide[1]


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(raw) == {"4", "202"}
    first = None
    for level, rows in raw.items():
        for who in ("Ada", "Bea"):
            readings = {}
            for label, bank in rows.items():
                assert bank["level"] == int(level)
                book = bank["books"][who]
                words = ORIGINAL["DECODE"](book)
                clock = ORIGINAL["CLOCK"](book)
                assert len(words) == len(clock["read"]) == len(clock["sample"])
                assert max(clock["sample"]) < min(clock["read"])
                readings[label] = observation(words)
            if first is None:
                first = readings
            assert first == readings
    for label, c in (("single", 0), ("plus", F(1, 2)), ("minus", -F(1, 2))):
        assert covers(first[label][0], (c, c))
    higher = first["higher"][0]
    mirrored = first["higher staggered"][0]
    assert mirrored[1] < 0 and max(higher[0], -mirrored[1]) <= min(
        higher[1], -mirrored[0]
    )

    # Forecast each odd-velocity ratio before loading either set of motion records.
    pairs = list(combinations(LABELS, 2))
    predictions = {
        (a, b): [ratio(first[b][i], first[a][i]) for i in (0, 1)] for a, b in pairs
    }
    _, odd = run_path(str(HERE.parent / "read.py"))["measure"]()
    for a, b in pairs:
        coherence, work = predictions[a, b]
        for q in (8, 16):
            motion = ratio(odd[b, q], odd[a, q])
            for forecast in (coherence, work):
                # Two independent bounded measurements of a ratio should overlap.
                assert max(forecast[0], motion[0]) <= min(forecast[1], motion[1])
                assert forecast[0] > 1
            normalized = ratio(motion, coherence)
            assert covers(normalized, (1, 1))
            print(
                q,
                a,
                "vs",
                b,
                "inertia ratio in ppm above unity (ports, work, motion, corrected)",
                *(
                    ORIGINAL["show"](tuple(10**6 * (x - 1) for x in z), 3)
                    for z in (coherence, work, motion, normalized)
                ),
            )


if __name__ == "__main__":
    main()
