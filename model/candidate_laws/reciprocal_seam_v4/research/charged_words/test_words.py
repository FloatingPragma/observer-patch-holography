"""Close field histories and compare every spatial turn on both copies."""

import numpy as np
import pytest

from ... import charts
from ..charged_ring import frames
from ..internal_charge.tree import OPENINGS
from . import statistics, words
from .source import Source


def test_strict_bookings_and_current_copies():
    for lead, opening in enumerate(OPENINGS):
        assert 4*opening.amplitude**2 == 1
        s = Source(opening, lead=lead)
        record = s.survey()
        assert np.all(record[:, 0] == [-3, 3, -3, 3, (9+lead)*9])
        assert np.all(record[:, 1] == [-3, 3, 0, 0, (8+lead)*9])
        assert all(not s.field.read(i, j) for i, j in s.edges)
    w = words.group()
    s = Source()
    x = s.seats[0][0][w.unit]
    s.move(0, x)
    initial = [s.field.read(i, j) for i, j in s.edges]
    s.translation(w.table[w.central])
    assert s.read(0, 0, w.central) == (-3, 3, -3, 3, 81)
    s.translation(w.table[w.central])
    assert [s.field.read(i, j) for i, j in s.edges] == initial
    with pytest.raises(ValueError):
        s.translation(range(60))


def test_two_strict_openings_and_coherent_exchange():
    for j in (19, 51):
        s = Source(OPENINGS[1], paired=True)
        s.populate(19, j, OPENINGS[2])
        assert s.labels[0] == s.labels[2] == 4
        field = [s.field.read(a, b) for a, b in s.edges]
        s.exchange()
        assert s.read(0, 1, j) == s.read(1, 1, 19) == (-3, 3, 0, 0, 162)
        s.exchange()
        assert [s.field.read(a, b) for a, b in s.edges] == field
    values = statistics.reports()
    for name, target in dict(turn=-1, aligned=1, opposite=0, antisymmetric=-1,
                             extra_turn=-1, marked=1/90).items():
        assert abs(values[name]-target) < 1e-10


def test_integer_table_and_chart_correspondence():
    w = words.group()
    assert words.certificate() == dict(words=120, trace=720, square=1440)
    # Independent ports and chronological words, including both lifts.
    turns = np.array([charts.vertex(i) for i in range(12)])
    for i, sequence in enumerate(w.words):
        a = np.eye(5)
        for j in sequence:
            a = turns[j] @ a
        assert np.linalg.norm(a-w.charts[i]) < 1e-12
        expected = np.asarray(w.ports[i])[np.asarray(w.ports)]
        assert np.array_equal(expected, np.array(w.ports)[w.table[i]])
        assert np.max(abs(a @ w.charts-np.array(w.charts)[w.table[i]])) < 1e-12
    p = w.projector()
    assert np.linalg.norm(p @ p-p) < 1e-12
    assert np.linalg.norm(w.total @ p-words.LOW*p) < 1e-12
    assert abs(np.trace(p)-4) < 1e-12
    assert np.linalg.eigvalsh(w.total)[4] > -3.001


@pytest.mark.parametrize("sign", (-1, 1))
def test_spin_from_sharp_addresses_and_a_second_intertwiner(sign):
    w = words.group()
    assert max(w.audit(sign)["errors"]) < 1e-12
    v = w.inputs(sign)
    assert np.linalg.norm(w.right(w.first) @ v-1j*sign*v) < 1e-12
    for j, first in enumerate((w.unit, w.second)):
        x, kept = w.prepare(sign, first)
        assert np.max(np.diff(kept)) <= 0
        assert .000245 < kept[-1] < .000246
        assert np.linalg.norm(x-v[:, j]) < 2e-11
        assert np.linalg.norm(w.z @ x+x) < 1e-12
    # Compare with the independent ten-route chart on all 120 translations.
    code = frames.code()[0]
    t = np.array([code.conj().T @ frames.turn(p, u) @ code
                  for p, u in zip(w.ports, w.charts, strict=True)])
    values, vectors = np.linalg.eigh(-1j*t[w.first])
    e = vectors[:, np.argmin(abs(values-sign))]
    f = np.array([e.conj() @ a.conj().T for a in t])/np.sqrt(60)
    assert np.linalg.norm(f @ f.conj().T-v @ v.conj().T) < 1e-12
    for j, a in enumerate(t):
        assert np.linalg.norm(w.left(j) @ f-f @ a) < 1e-12
    # A classical copy of the exact route removes the central contrast.
    marked = np.diag(abs(v[:, 0])**2)
    assert np.trace(marked @ w.z) == 0
