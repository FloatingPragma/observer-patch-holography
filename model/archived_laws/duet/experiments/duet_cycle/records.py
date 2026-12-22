"""Decode shared pages. Give the spectral reader only the anonymous counts."""

import gzip
from hashlib import sha256
from io import BytesIO

import numpy as np

from .run import ANGLES, ARCHIVE, PANELS, SHOTS, STOPS, Cycle


def take(file, n=1):
    b = file.read(n)
    if len(b) != n:
        raise ValueError("Incomplete publication")
    return int.from_bytes(b, "little")


def counts(file, indices, n, shots):
    seen = bytearray(shots)
    before = after = minus = paid = waits = 0
    for home, bit in enumerate(indices):
        book = BytesIO(file.read(take(file, 4)))
        for trial in range(shots):
            receipt = take(book, 2)
            if receipt // 2 != n:
                raise ValueError("Wrong number of exchanges")
            if home == 0:
                mask = take(book)
                if mask >= 32:
                    raise ValueError("Bad opening face")
                before += mask & 1
            if receipt & 1:
                if seen[trial]:
                    raise ValueError("Multiple receivers")
                seen[trial] = 1
                result, mask = take(book), take(book)
                if result not in (home, home + 20) or mask >= 32:
                    raise ValueError("Bad detector")
                minus += result // 20
                after += (mask >> bit) & 1
                while (reply := take(book)) != 3:
                    if reply > 3:
                        raise ValueError("Bad reply")
                    waits += 1
                spent = take(book)
                if spent > 1:
                    raise ValueError("Bad payment")
                paid += spent
        if book.read(1):
            raise ValueError("Extra pages")
    if not all(seen):
        raise ValueError("No receiver")
    return before, after, minus, paid, waits


def positions():
    # Public membership and order of each first face, independent of price.
    faces = Cycle(np.ones(20, int)).face_homes
    return [next(f.index(h) for f in faces if h in f) for h in range(20)]


def read(path=ARCHIVE):
    data = gzip.decompress(path.read_bytes())
    file = BytesIO(data)
    indices = positions()
    panels = []
    for _ in PANELS:
        rows = np.array(
            [[counts(file, indices, n, SHOTS) for n in STOPS] for _ in ANGLES]
        )
        a, b, _, paid, waits = rows.sum(axis=(0, 1))
        panels.append(((int(a), int(b), rows[:, :, 2].tolist()), int(paid), int(waits)))
    if file.read(1):
        raise ValueError("Extra panel")
    return sha256(data).hexdigest(), panels
