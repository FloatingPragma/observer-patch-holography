"""Acquire four localized work readings on the mounted chamber through ordinary v0.1 tickets."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
CHAMBER = HERE.parents[1] / "openwave/chamber"
sys.path[:0] = [str(HERE), str(CHAMBER)]
from carrier import capture  # noqa: E402
from read import T, GAIN, NORM_LIMIT, decode  # noqa: E402
from check import SITES, OPENINGS, inspect  # noqa: E402


def localized_words(start, height, sites):
    """Same midpoint flux, outer wall, nearest-neighbour operator and short-delay meter."""
    h = 1 / 16
    radii = h * np.arange(1, 4096)
    step = h / 1024
    offsets = (np.arange(1024) + 0.5) * step
    drop = np.empty(len(radii))
    for i in range(0, len(drop), 128):
        mid = radii[i : i + 128, None] + offsets
        drop[i : i + 128] = np.sum(step / mid**2, axis=1)
    kinetic = 1 / h**2
    diagonal = (
        kinetic - np.cumsum(drop[::-1])[::-1] + height * (np.arange(1, 4096) >= start)
    )
    return response_words(diagonal, -kinetic / 2, sites)


def response_words(diagonal, link, sites):
    """Localized signed return at the two registered laboratory delays."""
    assert np.max(np.abs(diagonal)) + 2 * abs(link) < NORM_LIMIT
    words = []
    for site in sites:
        for delay in (T, T / 2):
            term = np.zeros(len(diagonal), dtype=complex)
            term[site - 1] = 1
            total = 1.0 + 0j
            for order in range(1, 15):
                product = diagonal * term
                product[:-1] += link * term[1:]
                product[1:] += link * term[:-1]
                term = (-1j * delay / order) * product
                total += term[site - 1]
            words.append(int(np.rint(-total.imag * GAIN)))
    return words


def collect():
    earlier = json.loads((CHAMBER / "books.json").read_text())
    originals = {
        a["level"]: a["books"] for a in earlier["arms"] if a["label"] == "original"
    }
    result = []
    for label, (start, height) in OPENINGS.items():
        old = localized_words(start, height, (16, 32, 64, 128))
        for books in originals.values():
            assert all(decode(book)[-8:] == old for book in books.values())
        words = localized_words(start, height, SITES)
        for level, commissioning in originals.items():
            native = capture(level, words, commissioning)
            for book in native["books"].values():
                assert decode(book) == words
            result.append(dict(opening=label, **native))
    return result


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument(
        "--record",
        action="store_true",
        help="Write acquisitions, decoded readings, and replay",
    )
    if not __debug__:
        arg.error("Run with assertions enabled")
    mode = arg.parse_args()
    captures = collect()
    reports, cards = inspect(captures)
    for name, value in (
        ("books.json", captures),
        ("readings.json", reports),
        ("replay.json", cards),
    ):
        path = HERE / name
        if mode.record:
            path.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n")
        else:
            assert value == json.loads(path.read_text()), name
    print(
        f"{len(captures)} native acquisitions. All eight old local-site codes, training books, eight new readings per observer, intervals and replay verified."
    )
