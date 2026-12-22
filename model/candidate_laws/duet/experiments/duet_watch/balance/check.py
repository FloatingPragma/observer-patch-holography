"""Reveal the withheld spending, stationary answers and distant collections."""

import gzip
from hashlib import sha256
import json

import numpy as np

from . import reader, run

SHA = "d014faa59d5d5b17fc92b0ec0c6d372f02965425693a6d8da14f5be6dc06a110"


def records():
    raw = gzip.decompress(run.ARCHIVE.read_bytes())
    if sha256(raw).hexdigest() != SHA:
        raise ValueError("Check replay")
    return json.loads(raw)


def transfers(offers):
    replies = [bytes.fromhex(a) for a in offers]
    for i, reply in enumerate(replies):
        if (
            len(reply) < 2
            or any(a > 2 for a in reply[:-2])
            or reply[-2] != 3
            or reply[-1] != int(i < len(replies) - 1)
        ):
            raise ValueError("Incomplete withdrawal")
    if not replies:
        raise ValueError("Missing refusal")
    return len(replies) - 1


def redeemed(books):
    [(h, (slot, before, after))] = [
        (h, b["offers"]) for h, b in enumerate(books) if "offers" in b
    ]
    if h != slot // 5:
        raise ValueError("Wrong recipient")
    return transfers(after) - transfers(before)


def clocks(books):
    totals = []
    for b in books:
        bits = [bytes.fromhex(v) for v in b["faces"].values()]
        if len(bits) != 3 or any(len(row) != 32 for row in bits):
            raise ValueError("Missing face")
        totals.append(sum(int.from_bytes(row, "big").bit_count() for row in bits))
    return np.array(totals)


def outside(pred, k, n):
    lo, hi = reader.bands(k, n)
    return (pred < lo) | (pred > hi)


def verify(panels):
    graph = run.layout()[0]
    forecasts = [
        reader.predict(
            np.array([b["early"] for b in row["books"]]),
            run.PAIRS,
            graph,
            run.SHOTS,
            run.LATE,
        )
        for row in panels
    ]
    payments = []
    misses = []
    widths = []
    pwidths = []
    for row, (reading, p, w, late) in zip(panels, forecasts, strict=True):
        books = row["books"]
        credit = redeemed(books)
        if w != credit or not np.all(
            (reading.w[0] <= credit) & (credit <= reading.w[1])
        ):
            raise ValueError("Wrong work")
        payments.append(w)
        if outside(p, clocks(books), 768).any():
            raise ValueError("Wrong stationary prediction")
        actual = np.array([b["late"] for b in books])
        if np.any(actual.sum(axis=(0, 2)) != run.REMOTE):
            raise ValueError("Missing collections")
        misses.append(outside(late, actual[13].sum(axis=1), run.REMOTE))
        widths.extend(reading.w[1] - reading.w[0])
        pwidths.extend(reading.p[1] - reading.p[0])
    if sorted(payments) != list(range(33)):
        raise ValueError("Incomplete payments")
    return dict(
        redeemed=payments,
        misses=np.sum(misses, axis=(0, 2)).tolist(),
        by_stop=np.sum(misses, axis=0).tolist(),
        widest_work=float(max(widths)),
        widest_rate=float(max(pwidths)),
    )


if __name__ == "__main__":
    print(verify(records()))
