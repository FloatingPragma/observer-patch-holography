"""Compare the delivered real quadratures over equal lengths after both runs sealed."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import norm

from . import audit_l3, mixed, neighbor, replicate


def window(k):
    m = mixed.compare(k)
    return dict(
        mean=float(k.mean()),
        width=norm.isf(0.01 / 6) * np.sqrt(neighbor.VAR / k.size),
        score=m["score"],
    )


def slope(rate):
    return (2 / 15) * rate[:, :, 0] + (3 / 10) * rate[:, :, 2]


def run(long_root, short_root):
    short = []
    for who in (0, 1279):
        _, tape, _ = replicate.open_inbox(short_root, who)
        short.append(slope(tape["rate"]))
    np.testing.assert_array_equal(*short)
    n = len(short[0])
    _, tape, digest = neighbor.delivered(long_root)
    k = slope(tape["rate"])
    del tape
    _, tape, _ = audit_l3.delivered(long_root)
    np.testing.assert_allclose(k, tape["rate"] @ [2 / 15, 0, 3 / 10, 0], atol=1e-13)
    assert 2 * n < len(k)
    return dict(
        long_digest=digest,
        short_digest=replicate.records.booking.digest(short_root / "manifest.json"),
        length=n,
        long_start=window(k[:n]),
        long_end=window(k[-n:]),
        short=window(short[0]),
    )


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
