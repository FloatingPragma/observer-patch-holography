"""An aperture bound from the already stored signs, including the reference error."""

import json

from flint import arb, ctx

from . import compare


def certify(n, count, prob, side):
    """One-sided binomial divergence inequality on a declared side."""
    p = arb(str(prob))
    x = arb(count) / n
    assert (x - p) * side > 0
    log_loss = (1 - x) * ((1 - x) / (1 - p)).log()
    if count:
        log_loss += x * (x / p).log()
    assert n * log_loss > 20


def test_signs():
    data = json.loads((compare.HERE / "readings.json").read_bytes())
    assert json.loads(json.dumps(compare.sky.registration())) == data["registration"]
    n = 2 * data["accepted_pairs"]
    rows = data["rows"]
    assert n == 524288 and len(rows) <= 12
    blank, tilted, mixed = [
        next(
            r for r in rows if (r["word"], r["arms"], r["fraction"], r["marked"]) == key
        )
        for key in (
            ("01", "", 1, False),
            ("0101", "A", 1, False),
            ("01", "A", 0.25, False),
        )
    ]
    with ctx.workprec(192):
        # Two signs, both tails, every setting. The stored data came first.
        assert 4 * len(rows) * arb(-20).exp() < arb("1e-7")
        certify(n, n - blank["Y_plus"], ".00004", -1)
        certify(n, n - tilted["Y_plus"], ".0016", -1)
        certify(n, tilted["Z_plus"], ".4715", -1)
        certify(n, n - mixed["Y_plus"], ".0016", 1)
        y0 = 1 - 2 * arb(".00004")
        y1 = 1 - 2 * arb(".0016")
        z = 1 - 2 * arb(".4715")
        s0 = (1 - y0**2).sqrt()
        s1 = (1 - y1**2).sqrt()
        assert y0 * y1 - s0 * s1 > 0
        assert z * y0 - s0 > arb(".044")
        assert s0 + s1 < arb(".093")


def test_angular_margin():
    with ctx.workprec(192):
        # For u in [0,.1], the excess divided by u/2 lies in [1,b].
        t = arb(".9").sqrt()
        b = 2 / (t * (1 + t))

        def integral(j):
            return 1 - 1 / (j - arb(".9") * arb(j).log())

        r1 = arb(64) / 39
        r2 = integral(3) / integral(2)
        # The outer segment contributes the ratio less one.
        a = (1 + (r1 - 1) * b) * 101 / 99
        c = (1 + (r2 - 1) / b) * 99 / 101
        assert a < arb("1.728") and c > arb("1.740")
