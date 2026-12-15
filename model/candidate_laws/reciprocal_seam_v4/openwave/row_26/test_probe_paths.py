"""Independent colour and path controls for the two probes."""

from fractions import Fraction
import json

from flint import ctx

from . import probe_paths as p


def test_each_local_triple_matches_exactly_and_complex_cycles_are_oriented():
    rates = p.parameters()
    for offset in (0, 3):
        for q in p.S3:
            z = list(range(6))
            z[offset : offset + 3] = [i + offset for i in q]
            base, x, y = p.product_moment(tuple(z))
            assert p.moments(tuple(z)) == (
                (base, 0),
                *((a * x + b * y, 0) for a, b in zip(*rates)),
            )
    # HGF -> GFH under HG followed by GF. Reversing the order conjugates its mean.
    fwd = p.moments((1, 3, 2, 0, 4, 5))
    rev = p.moments((3, 0, 2, 1, 4, 5))
    op = p.n.swap("GF") @ p.n.swap("HG")
    assert fwd[0][1] < 0
    for (x, y), (a, b), (src, den) in zip(fwd, rev, p.sources(), strict=True):
        assert (x, y) == (a, -b)
        assert (x, y) == tuple(Fraction(t, den) for t in p.n.read(src, op))


def test_earliest_and_signed_responses():
    receipt = p.report()
    assert receipt == json.loads(p.OUT.read_bytes())
    tab = receipt["signals"]

    def diff(name):
        z = tab[name]
        return [y - x for x, y in zip(z[:5], z[5:], strict=True)]

    assert tab["C5"][1] < 0
    for site, mark, excess in (
        ("C", 6, -0.04579234028),
        ("D", 6, 0.04579234028),
        ("G", 7, 0.01759525550),
        ("H", 8, 0.01718273392),
        ("I", 9, 0.00507253498),
        ("signed", 6, 0.18316936111),
        ("nonzero", 6, -0.04579234028),
    ):
        for earlier in range(5, mark):
            assert diff(f"{site}{earlier}") == [0] * 5
        change = diff(f"{site}{mark}")
        assert abs(change[0] / p.SCALE - excess) < 1e-10
        assert all(change)
    # Up to last-place certified rounding, test the +4 blindness for all slopes.
    for c, d, w, h in zip(*(diff(k) for k in ("C6", "D6", "signed6", "nonzero6"))):
        assert abs(c + d) <= 2 and abs(4 * c + w) <= 5 and abs(c - h) <= 2


def test_omit_bridge_keeps_idle_phase_and_local_reads_blind_to_the_joint():
    with ctx.workprec(144):
        rates = p.parameters()
        for j, state in enumerate(p.walks(omit=True), 1):
            if j < 5:
                continue
            vals = dict(p.predictions(state, rates))
            assert all(sum(x in "CBFA" for x in mask) == 1 for mask in vals)
            for site in p.SITES:
                for i in range(5):
                    gap = sum(
                        row[i] - row[i + 5]
                        for mask, row in vals.items()
                        if site in mask
                    )
                    assert abs(gap) < 1e-25
