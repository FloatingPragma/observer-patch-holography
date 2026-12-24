"""Check the transfer formula and two indistinguishable signed commands."""

import gzip
import pytest
from flint import arb, arb_mat, ctx

from .. import architecture, instrument, law, run
from .pulse import (
    ROOT,
    GAIN,
    RING,
    LAST,
    angular,
    exclude_wraps,
    rounded,
    short_prediction,
    words,
)

LONG = "4600250.46426"


def test_inverse_and_first_return():
    seen = words(20)
    assert seen == words(80) and len(seen) == 2
    with ctx.workprec(160):
        oriented = set()
        for a, b in seen:
            y = tuple(b[i] for i in RING)
            s, h, row = angular(y)
            oriented.add(row)
            assert short_prediction(y) == a
            assert rounded(s * arb(LONG)) == (a, b)
            w = 2 * (2 * arb.pi() / 5).sin()
            assert abs(w * (arb(LONG) - h) - 2 * arb.pi() * LAST) < arb(1) / 1000
        # The two observed rings are exact reflections.
        assert len(oriented) == 1
        exclude_wraps(oriented.pop())


def test_independent_matrix_exponential():
    """Compare every bin to the law coefficients without using the mode formula."""
    with ctx.workprec(224):
        golden = (1 + arb(5).sqrt()) / 2
        gen = (
            arb_mat(instrument.A0[0].tolist())
            + arb_mat(instrument.A1[0].tolist()) * golden
        )
        for t in (arb(str(instrument.P)) - golden, arb(LONG)):
            for scale in (-1, 1, arb(1) / 2, -arb(1) / 2):
                matrix = (gen * (scale * t)).exp()
                for j, col in enumerate(rounded(scale * t)):
                    for i, k in enumerate(col):
                        assert abs(GAIN * matrix[i, j] - k) < arb(1) / 2


@pytest.mark.parametrize("size", [20, 80])
def test_same_journals_and_discriminating_calibration(size):
    g = architecture.bind()[size]
    reverse = size == 80
    setting = instrument.phi + float(LONG)
    rows = []
    for kind, i, seed, args, flip in run.cases():
        if kind == "triad":
            pages = run.send(g, seed, *args, reverse, setting)
        else:
            pages = run.crossed(g, seed, *args, reverse, setting, flip)
        rows.append((kind, i, seed, run.pack(pages)))
    assert run.encode(rows) == gzip.decompress(
        (ROOT / f"homes{size}.json.gz").read_bytes()
    )

    # Registered instrument control. Both authors halve the strength.
    for sign in (-1, 1):
        v = (sign / 2,) + (0,) * 11
        for p, expected in ((instrument.P, 4096), (setting, 3413)):
            _, history = law.publish(g.mesh, {law.key: (v, v)}, p, reverse)
            assert len(history) == size
            for journal in history.values():
                first, second = law.read(journal)[law.key]
                assert first == second and first[0][0] == expected
