"""Check the per-home confidence calculation independently of the replays."""

import numpy as np
from scipy.stats import binom
from . import single


def test_one_sided_coverage():
    n = 256
    endpoints = np.array([single.lower_probability(k, n) for k in range(n + 1)])
    assert endpoints[0] == 0 and (np.diff(endpoints) > 0).all()
    # Limit as the true probability approaches each endpoint from below.
    assert binom.sf(np.arange(n), n, endpoints[1:]).max() <= 0.001
    np.testing.assert_allclose(endpoints[-1], 0.001 ** (1 / n), rtol=0, atol=2e-12)


def test_reference_and_controls():
    from .test_receipts import receipt

    first = receipt("repeat.json")
    later = receipt("single.json")
    assert len(single.STREAMS) == later["runs"] == 2048
    assert min(single.STREAMS) > max(single.repeat.STREAMS) > 639
    assert first["runs"] == len(single.repeat.STREAMS)
    assert later["home"] == first["homes"][1] == 29
    assert later["booking"] == first["booking"] == single.repeat.KEY
    assert later["write"] == first["write"] == 21
    assert (
        len(
            {receipt("detector.json")["manifest"], first["manifest"], later["manifest"]}
        )
        == 3
    )
    assert single.OPENING_UPPER - 1e-6 < first["ordinary"][1] < single.OPENING_UPPER
    l = single.lower_probability(later["plus"], later["runs"])
    upper = (single.OPENING_UPPER + later["epsilon"] - l) / single.MIN_SLOPE
    np.testing.assert_allclose(
        [later["lower"], later["upper_radians"]], [l, upper], atol=1.0e-10
    )
    # Rebuild both repeat scores from only the two observed totals.
    from . import detector

    y = np.arange(first["runs"])[:, None] < np.array(first["plus"])
    p, q, r = (np.array(first[k]) for k in ("ordinary", "alternate", "pad"))
    eps = receipt("measured.json")["tolerance"]
    np.testing.assert_allclose(
        [detector.bet(y, p, q, r), detector.bet(y, q, p, eps)],
        [first["against_box"], first["against_opening"]],
        atol=1.0e-10,
    )
