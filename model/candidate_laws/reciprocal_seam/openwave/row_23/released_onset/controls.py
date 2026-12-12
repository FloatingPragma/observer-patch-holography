"""Exact branch checks on the two addressed words and a charged swap control."""

from fractions import Fraction
from .prediction import HERE, digest
from .... import electric as law


def branch_checks():
    quiet = swaps = 0
    for x, y in ((law.DOUBLE, law.VACANT), (law.VACANT, law.DOUBLE)):
        terms = law.repair_terms(x, y)
        assert len(terms) == 4
        for coin in (0, 1):
            alternatives = [t for t in terms if t.collar[0] == coin]
            assert len(alternatives) == 2
            assert {t.left for t in alternatives} == {4, 5}
            assert sum(t.amplitude for t in alternatives) == 0
            for t in alternatives:
                assert abs(t.amplitude) * 2 == 1 and {t.left, t.right} == {4, 5}
                for contact in (t.left, t.right):
                    for other in range(7):
                        for a, b in ((contact, other), (other, contact)):
                            flux = Fraction(1, 7) + t.flux
                            (q,) = law.repair_terms(a, b, flux)
                            assert (q.left, q.right, q.flux, q.amplitude) == (
                                a,
                                b,
                                flux,
                                1,
                            )
                            quiet += 1
                s = law.swap_term(t.left, t.right, t.flux)
                assert (s.left, s.right) == (t.right, t.left)
                assert abs(s.flux - t.flux) == 3
                twice = law.swap_term(s.left, s.right, s.flux)
                assert (twice.left, twice.right, twice.flux) == (
                    t.left,
                    t.right,
                    t.flux,
                )
                swaps += 1
    return dict(
        quiet_cases=quiet,
        booked_cases=swaps,
        electric_sha256=digest(HERE.parents[2] / "electric.py"),
    )
