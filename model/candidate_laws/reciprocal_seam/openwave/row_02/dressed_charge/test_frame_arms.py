"""Independent checks for the 30-arm vacancy transfer."""

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.electric import ElectricField, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import frame_arms as m


def test_registration_and_stationary_measurement():
    owners = set()
    for path, arms, spare in m.copies():
        block = set(path+sum(arms, ())+spare)
        assert not owners & block
        owners.update(block)
    assert len(owners) == 1080
    blank, f = m.blank()
    assert len(f) == len(blank)-1 == 1176 and len(m.closed()) == 797
    assert len(m.contacts()) == 29 and len(m.connect()) == 126
    assert m.standing() == 4200
    for k, (p, _, d) in enumerate(m.copies()):
        assert blank[d[0]] == 5 and not any(blank[i] for i in p)
        word, f = m.basis(k)
        assert word[p[0]] == 5 and word[d[0]] == 0
        assert sum(x*x for x in f.values()) == 4191
        assert sum(word[i] != 0 for path in m.support() for i in path) == 1
        assert {i for i in blank if word[i] != blank[i]} == {p[0], d[0]}


def filling(active):
    word, f = (v.copy() for v in m.blank())
    for slot in active:
        path, _, spare = m.copies()[slot]
        m.book(word, f, path[0], spare[0])
    return word, f


@pytest.mark.parametrize("i", (-1, 0, 16, 21))
def test_parallel_pads_and_atomic_transfers(i):
    _, span, expected = m.calibration()
    assert (span, expected) == (5106, 20856242)
    left, right = m.contacts()[i]
    for active in ((), (left,), (right,), (left, right), (1, 5, 6, 20, 27), tuple(range(30))):
        word, f = filling(active)
        meter = ElectricField(f, f)
        tags = {q: q for q in word}
        now = sum(v*v for v in f.values())
        count = total = 0
        for moves, steps in m.schedule(i):
            assert len(set(sum(moves, ()))) == 2*len(moves) and steps > 0
            for a, b in moves:
                prior = meter.read(a, b)
                term = swap_term(word[a], word[b], prior)
                meter.apply_term(a, b, term)
                word[a], word[b] = term.left, term.right
                tags[a], tags[b] = tags[b], tags[a]
                now += term.flux**2-prior**2
            meter.step()
            total += steps*now
            count += steps
        assert (count, total) == (span, expected)
        after, fields = filling([m.moved(k, i) for k in active])
        assert word == after and all(meter.read(*e) == v for e, v in fields.items())
        for k in range(30):
            p, _, s = m.copies()[k]
            q, _, t = m.copies()[m.moved(k, i)]
            assert (tags[q[0]], tags[t[0]]) == (p[0], s[0])


def test_pair_cross_terms_and_all_two_slot_timings():
    gates, span, expected = m.calibration()
    assert m.raw(0)[2] == -8280
    for i, gate in gates.items():
        a, b = m.contacts()[i]
        const, linear, mixed = m.raw(i)
        x = np.zeros((435, 30), dtype=int)
        x[np.arange(435)[:, None], np.column_stack(np.triu_indices(30, 1))] = 1
        total = np.zeros(len(x), dtype=int)
        for row, (pre, post, w) in enumerate(gate["rows"]):
            x[:, list(pre)] ^= 1
            if row % 2 and i >= 0:
                x[:, [a, b]] = x[:, [b, a]]
            total += w*(const+x@linear+mixed*x[:, a]*x[:, b])
            if not row % 2 and i >= 0:
                x[:, [a, b]] = x[:, [b, a]]
            x[:, list(post)] ^= 1
        y, z = [v for _, v in gate["support"]]
        np.testing.assert_array_equal(total+span*4065+21*y+z, np.full(len(x), expected))


def test_image_convention():
    for perm in (tuple(range(30)), tuple(reversed(range(30))),
                 tuple((7*i+11) % 30 for i in range(30))):
        result = m.transfer(perm)
        at = np.arange(30)
        for g in result["gates"]:
            if g >= 0:
                a, b = m.contacts()[g]
                at[a], at[b] = at[b], at[a]
        np.testing.assert_array_equal(at[list(perm)], np.arange(30))
        assert result["steps"] == 2221110 and result["squares"] == 9072465270
    with pytest.raises(ValueError):
        m.transfer((1,)*30)
