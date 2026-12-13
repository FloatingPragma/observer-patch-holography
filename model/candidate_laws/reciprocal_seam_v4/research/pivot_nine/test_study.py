from collections import defaultdict
from fractions import Fraction as F
from . import study as s


def test_enrolled():
    sites, leg = s.path()
    assert (
        len(sites) == 456
        and sites[-2:] == [1557806851, 1557806850]
        and leg == 1557806862
    )
    assert s.trial(0) == {2: F(1, 3), 1: F(1, 9), -2: F(5, 9)}
    assert s.trial(1) == {2: F(1, 3), 1: F(5, 9), -2: F(1, 9)}
    assert sum(s.law(447, 1).values()) == 1 and s.law(447, 1)[447] == F(1, 2**447)


def test_direct_short_sweep():
    for p in (0, 1):
        for labels in s.patterns(p):
            for visits in (1, 2):
                v = {labels + (0,) * 5: 1}
                for j in range(12):
                    for _ in range(visits):
                        out = defaultdict(complex)
                        for word, amp in v.items():
                            f, g = s.prefix(word)[j + 1 : j + 3]
                            for t, a in s.circuit(
                                s.Word(*word[j : j + 3], f, g)
                            ).items():
                                w = word[:j] + t[:3] + word[j + 3 :]
                                assert s.prefix(w)[j + 1 : j + 3] == t[3:]
                                assert all(
                                    tuple(i for i in w[k::2] if i) == labels[k::2]
                                    for k in (0, 1)
                                )
                                out[w] += amp * a
                        v = {w: a for w, a in out.items() if a}
                assert {
                    max(i for i, x in enumerate(w) if x) - 8: F(
                        (a * a.conjugate()).real
                    )
                    for w, a in v.items()
                } == s.law(5, visits)
