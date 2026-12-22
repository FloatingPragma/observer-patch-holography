from hashlib import sha256
import gzip
import json

import numpy as np
from flint import arb, ctx

from ...duet_watch.balance.check import redeemed
from . import late, mean, read


def test_all_nonzero_splits_and_source_placements():
    # The complete graph check makes the six shell calculation independent
    # of the name of the source. Include the two end shells.
    for site in range(20):
        d = read.distance(site)
        for h, row in enumerate(read.ADJ):
            assert (
                sorted(d[row] - d[h])
                == [
                    [1, 1, 1],
                    [-1, 1, 1],
                    [-1, 0, 1],
                    [-1, 0, 1],
                    [-1, -1, 1],
                    [-1, -1, -1],
                ][d[h]]
            )
    with ctx.workprec(192):
        previous = arb(1) / 20
        for deposit in range(1, 20):
            value = mean.mean(13, deposit, 1, 20 - deposit)
            residence = 1 / (1 + 19 * (-arb(deposit) / 64).exp())
            assert value.rad() < arb("1e-40")
            assert previous < value < residence
            previous = value


def test_all_controllers_and_withdrawals():
    raw = gzip.decompress(late.ARCHIVE.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "623c57b0f78eb4bf2873a3196d0f055fbed4dbe2e493d7be0089587bb4f0a969"
    )
    predictions = read.records()
    for panel, early, survey in zip(
        json.loads(raw), predictions, read.surveys(), strict=True
    ):
        pages = panel["books"]
        mask = late.stops(survey["books"])
        [(holder, stop)] = [(h, b["stop"]) for h, b in enumerate(pages) if "stop" in b]
        assert 1 <= stop <= 12288 and mask[holder, stop - 1]
        site, deposit, label, w = read.review([b["slots"] for b in early["books"]])[0]
        assert w == redeemed(pages)
        target = panel["recipient"]
        assert target == early["recipient"]
        counts = np.array([b["arrivals"] for b in pages])
        assert counts.shape == (20, 20) and np.all(counts.sum(axis=0) == late.N)
        lo, hi = read.bounds(counts[target], late.N, 0.01 / 240)
        if site is None:
            assert np.all((lo <= 0.05) & (0.05 <= hi))
        else:
            assert target == site
            assert np.all(lo > 0.05)
            # Check the numerical values quoted for the infinite average.
            average = mean.mean(site, deposit, label, w)
            expected = {4: 0.05119781, 8: 0.05174713, 12: 0.05196710, 16: 0.05224252}
            assert abs(float(average) - expected[deposit]) < 5e-9
