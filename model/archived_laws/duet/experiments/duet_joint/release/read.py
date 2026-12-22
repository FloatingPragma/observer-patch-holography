"""Weigh from a single return counter. Audit the withdrawals separately."""

import gzip
from hashlib import sha256
import json

from flint import arb, ctx
import numpy as np

from ..gap.reader import invert
from ...duet_watch.balance.check import transfers
from .run import ARCHIVE, STOPS, SHOTS

SHA = "803a2c6bd5154551fddd44ce0e8ed5ac00ad550b6bcb3fe735a044e9b50c6e1d"


def certify():
    """Common to every placement. No amount or count of pairs is needed."""
    with ctx.workprec(160):
        hi = ((arb(5).sqrt() - 3) / 32).exp()
        lo = hi * (-arb(1) / 64).exp()
        t = (arb(20) / 64) ** 2
        spread = t * (hi**2 - lo**2)
        gap = lo**2 * (1 - arb(5).sqrt() / 3) - spread
        if not gap > 0:
            raise ValueError("No spectral separation")
        rotation = spread / (arb(2).sqrt() * gap)
        s = 1 / arb(2).sqrt()
        ratio = (hi / lo).sqrt()
        horizontal = max(abs(lo * s / ratio - s), abs(hi * s * ratio - s))
        vertical = max(
            abs((1 - hi**2 / 2 - t * hi**2 / 4).sqrt() / ratio - s),
            abs((1 - lo**2 / 2).sqrt() * ratio - s),
        )
        residual = (horizontal**2 + vertical**2).sqrt() + rotation
        error = 4 * residual**2 / (1 - t * hi**2 / 4)
        if not error < arb("0.016"):
            raise ValueError("Too much leakage")
        return error


def estimate(returns):
    """The only input from a run is the list of even-slot counts at 5."""
    if len(returns) != len(STOPS) or any(not 0 <= k <= SHOTS for k in returns):
        raise ValueError("Bad return counter")
    books = [[[k, SHOTS - k] for k in returns]]
    branches = invert(books, STOPS, 0, absolute=0.016)
    hi = np.exp((np.sqrt(5) - 3) / 32)
    lo = hi * np.exp(-1 / 64)
    ends = np.array([branches[0][0], branches[-1][1]])
    return 128 * np.sin(ends / 2) / np.array([hi, lo])


def records():
    raw = gzip.decompress(ARCHIVE.read_bytes())
    if sha256(raw).hexdigest() != SHA:
        raise ValueError("Check replay")
    return json.loads(raw)


def forecast(rows):
    certify()
    return np.array(
        [estimate([counts[3] for counts in row["books"][5]["slots"]]) for row in rows]
    )


def audit(rows, intervals):
    result = []
    for row, (lo, hi) in zip(rows, intervals, strict=True):
        [(h, (slot, offers))] = [
            (h, b["redemption"])
            for h, b in enumerate(row["books"])
            if "redemption" in b
        ]
        count = transfers(offers)
        if not (h == slot // 5 and np.ceil(lo) == count == np.floor(hi)):
            raise ValueError("Wrong or ambiguous payment")
        bills = row["bills"]
        if not (transfers(bills["measured"]) == count == len(bills["undo"])):
            raise ValueError("Different receipt")
        if count != 2 * len(bills["strict"]):
            raise ValueError("Different release")
        result.append(count)
    return result


if __name__ == "__main__":
    data = records()
    predictions = forecast(data)
    print(predictions)
    print(audit(data, predictions))
