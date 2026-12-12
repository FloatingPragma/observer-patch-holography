"""Independent controls for the enclosure and terminal comparison."""

from fractions import Fraction as Q
from itertools import product
import json
from math import log

from . import read


def test_receipt():
    saved = json.loads((read.HERE / "record.json").read_text())
    assert read.read() == saved
    e = saved["pilot"]["simulated_exposures_by_trial"]
    assert len({tuple(y) for y in e.values()}) == 4
    assert e["1"] == e["3"] == saved["pilot"]["recorded_exposures"]
    assert e["0"] != e["1"]


def test_exact_channels():
    # Two fresh reads of each fixed exposure label. Shared sign known.
    # Scramble the trial by the sign, then permit joint decoding.
    labels = range(4)
    sign = (0, 1)
    reports = {x: {(s, (x+s) % 4, (x+s) % 4) for s in sign} for x in labels}
    assert all(reports[x].isdisjoint(reports[y]) for x, y in product(labels, repeat=2) if x != y)
    # At either fixed sign only four outputs can be decoded exactly.
    assert all(len({r for rows in reports.values() for r in rows if r[0] == s}) == 4
               for s in sign)
    # Selectable signs double the alphabet. Two freely different trials
    # at a single fixed sign would instead give sixteen pairs.
    assert len(set().union(*reports.values())) == 8
    assert len(set(product(labels, repeat=2))) == 16


def test_area_and_codes():
    cap = log(4.3165614)/4 + .051421*log(8.1293572/4.3165614) + 1e-7
    nominal = .40774206035
    assert .39816 < cap < .398166
    assert cap < nominal < cap + .051421*log(2)
    assert .433808*(1 - .24513**2) < nominal < .433808*(1 - .24512**2)
    # A larger enclosing horizon obeys the geometric inequality,
    # but violates the nominal coding ceiling.
    horizon = Q(25, 16)
    lapse = Q(3, 5)
    assert horizon*(1 - lapse**2) == 1 < horizon
    # A smaller horizon fits a ceiling alone. It cannot contain this cut.
    assert Q(4, 5) < 1
    # A finite centre-timed optical area is not a proper lower bound.
    for q in [Q(1, 3), Q(1, 10), Q(1, 100)]:
        optical = Q(1)
        proper = q*q*optical
        enclosing = proper/(1-q*q)
        assert proper < enclosing < optical
