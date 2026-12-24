"""Reply fractions from a blank-mixture constraint and a helper-order equality.

All counters below come from memory.check. None of the comparisons asks
the instrument for its sampling probabilities.
"""

from fractions import Fraction as F
from functools import cache

from . import memory


HELPER = "IIIXI"
CONTACT = "XZIII"
PREP = ("YIIII", "IYIII", "IIYII", "ZIXII", "IIZII", "IIIYI", "IXIZI")


@cache
def calibration():
    s = memory.blank(5)
    for q in PREP:
        assert memory.reading(s, q) == 0
        s = memory.check(s, q, 1)
    assert memory.reading(s, HELPER) == memory.reading(s, CONTACT) == 0
    after_helper = tuple(
        memory.reading(memory.check(s, HELPER, sign), CONTACT) for sign in (1, -1)
    )
    after_contact = tuple(
        memory.reading(memory.check(s, CONTACT, sign), HELPER) for sign in (1, -1)
    )
    assert after_helper[0] == -after_helper[1] > 0
    assert after_contact[0] == -after_contact[1] > 0
    # A sharp pole available in the actual T menu.
    t = memory.blank(5)
    for q, w in zip(
        ("ZIIII", "IYIII", CONTACT, "IXIII", "IYIII", CONTACT, "IXIII"),
        (1, 1, 1, -1, 1, 1, 1),
        strict=True,
    ):
        t = memory.check(t, q, w)
    assert memory.reading(t, "ZIIII") == 1
    assert not memory.check(t, "ZIIII", -1)
    return after_helper[0], after_contact[0]


def fraction(counts, a):
    """Solve the zero-mean blind mixture, using a pole or the D contact."""
    t = memory.reading(counts, a)
    if t == 0:
        return F(1, 2)
    if len(a) - a.count("I") == 1:
        reference, mean = F(1), F(1)
    else:
        reference, mean = calibration()
        if a != CONTACT or abs(t) != reference:
            raise ValueError("No matched weak calibration on the issued menu")
    # Mix the test with the opposite calibration on the ratio of
    # absolute contrasts. Blank fairness requires the same ratio of means.
    return (1 + t * mean / reference) / 2
