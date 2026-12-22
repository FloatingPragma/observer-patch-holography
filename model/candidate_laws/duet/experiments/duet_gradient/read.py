"""Read the two clocks from their published reply masks alone."""

from collections import defaultdict
import gzip
from hashlib import sha256
import json

import numpy as np
from scipy.stats import beta

from . import run

TAIL = 0.01 / 200
SHA = "0294346c3c158ed05684d8a4f3517f36b85b360094899af2e397630d0267132a"


def records():
    raw = gzip.decompress(run.ARCHIVE.read_bytes())
    if sha256(raw).hexdigest() != SHA:
        raise ValueError("Check replay")
    return json.loads(raw)


def count(page, edge):
    blocks = [r for r in page if r[0] == 3]
    if not blocks:
        return None
    [(code, link, choice, word)] = blocks
    if (link, choice) != ((21, 0) if edge == 21 else (17, 1)):
        raise ValueError("Unexpected probe")
    replies = np.frombuffer(bytes.fromhex(word), np.uint8)
    if np.max(replies) > 3:
        raise ValueError("Invalid answer")
    a, b = int((replies & 1).sum()), int((replies >> 1).sum())
    return np.array([a, b, len(replies)] if edge == 21 else [b, a, len(replies)])


def log_change(book):
    a, b, n = book
    if not 0 < min(a, b) <= max(a, b) < n:
        raise ValueError("Unresolved rate")
    k = np.array([a, b])
    low = beta.ppf(TAIL, k, n - k + 1)
    high = beta.isf(TAIL, k + 1, n - k)
    return np.log([low[0] / high[1], high[0] / low[1]])


def forecast(first, calibration):
    gain = log_change(calibration)
    if gain[0] <= 0:
        raise ValueError("Calibration includes zero")
    observed = log_change(first)
    possible = np.array([5 * o / g for o in observed for g in gain])
    choices = [j for j in range(-4, 5) if min(possible) <= j <= max(possible)]
    return [min(possible), max(possible)], choices, observed / 5


def overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def clocks(rows):
    groups = defaultdict(list)
    for arm, trial, _, _, books in rows:
        if arm == "free":
            continue
        if arm == "calibration":
            block = count(books[10], 17)
            if block is None or block[2] != 4096:
                raise ValueError("Incomplete calibration")
            groups[arm].append(block)
            continue
        primary = count(books[5], 21)
        if primary is not None:
            if primary[2] != 2048:
                raise ValueError("Incomplete block")
            groups[arm].append((trial % 2, primary, books[10]))
        elif count(books[10], 17) is not None:
            raise ValueError("Missing first meeting")
    cal = np.sum(groups.pop("calibration"), axis=0)
    out = {}
    for arm, entries in groups.items():
        for label in ([None] if arm == "reserve" else [None, 0, 1]):
            batch = [r for r in entries if label is None or label == r[0]]
            first = np.sum([r[1] for r in batch], axis=0)
            bounds, values, predicted = forecast(first, cal)
            later = [count(page, 17) for _, _, page in batch]
            if any(row is None or row[2] != 8192 for row in later):
                raise ValueError("Missing second meeting")
            second = np.sum(later, axis=0)
            observed = log_change(second)
            out[arm, label] = dict(
                n=len(batch),
                first=first,
                second=second,
                bounds=bounds,
                values=values,
                predicted=predicted,
                observed=observed,
                match=overlap(observed, predicted),
            )
    return cal, out


if __name__ == "__main__":
    cal, table = clocks(records())
    print(cal, log_change(cal))
    for k, q in table.items():
        print(
            k,
            q["n"],
            np.round(q["bounds"], 4),
            q["values"],
            np.round(q["observed"], 6),
            q["match"],
        )
