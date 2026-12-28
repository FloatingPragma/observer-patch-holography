"""Predict both observers' locally segmented words while advancing each excess once."""

import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "held"))
from predict import N, DONORS, measured_hands, packed  # noqa: E402

QUERIES = (0, 1) * 25


def load(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def save(name, value):
    (HERE / name).write_bytes(gzip.compress(packed(value), mtime=0))


def forecast(cal):
    result = []
    near = cal["near"]
    for row in cal["openings"]:
        priority = cal["priority"][int(row["reverse"])]
        initial = measured_hands(row["books"], near, priority)
        arrivals = [
            {u: 3 + i for i, u in enumerate(priority[h]) if u >= 0} for h in (0, 1)
        ]
        menu = []
        for donor in DONORS:
            hand = initial.copy()
            books = [[bytearray()], [bytearray()]]
            for turn, site in enumerate((donor, *QUERIES)):
                if turn:
                    # Only the observer admitting this challenge opens a new segment.
                    books[site].append(bytearray())
                while site is not None and site < N:
                    d = hand[site]
                    target = near[site][d]
                    hand[site] = (d + 1) % 3
                    if site in (0, 1):
                        books[site][-1].append(d)
                    if target in (0, 1):
                        books[target][-1].append(arrivals[target][site])
                    site = target
            # Exclude both suffixes following the local closing marks.
            menu.append([[seq.hex() for seq in book[:-1]] for book in books])
        result.append(menu)
    return result
