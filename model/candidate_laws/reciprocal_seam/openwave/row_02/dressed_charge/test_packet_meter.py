from math import exp, hypot

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import packet_meter as p


def test_unselected_recoil_and_three_blanks():
    # Simultaneous control of all 200 binary frequencies.
    assert 400*exp(-2*p.TRIALS*p.RADIUS**2) < 0.00005
    runs = p.acquire()
    for load, exact, work, speed in [(0, 31/10, .27923, .16113), (8, 1183/74, .05405, .03111)]:
        row = runs[load]['stationary']
        assert row['work_floor'] > work and row['velocity_floor'] > speed
        for lo, hi in row['inertia']:
            assert lo < exact < hi
        records = p.decode(row['counts'])
        # A sign error at one mirror removes the certificate.
        assert min(p.margins({**records, -5: records[5]})) <= 0
        for name in ('marked', 'uniform', 'sharp'):
            blank = runs[load][name]
            assert min(blank['work_floor'], blank['velocity_floor']) <= 0
            assert blank['inertia'] == [None, None]


@pytest.mark.parametrize('kicks', [(0, 3, -3, 5, -5), (1, 2, -3, 11, -4),
                                   (0, 5, -2, 1, -6), (0, -3, 3, -5, 5)])
def test_free_packet_with_arbitrary_offsets(kicks):
    def read(q):
        e, v = 12., -5.
        for w, r, start in [(.2, 1., -7.), (.5, .2, 4.), (.3, 3., 1.)]:
            energy = hypot(r, q+start)
            e += w*energy
            v += w*(q+start)/energy
        return e, v

    for a in kicks:
        for b in kicks:
            gain = read(b)[0]-read(a)[0]
            assert (read(a)[1]+5)*(b-a) <= gain+1e-12
            assert gain <= (read(b)[1]+5)*(b-a)+1e-12
    assert min(p.margins(dict(zip(p.WORDS, map(read, kicks))))) <= 0


def test_missing_or_invalid_counters_fail_closed():
    counts = dict.fromkeys(p.WORDS, [0]*5)
    for invalid in ([-1]*5, [p.TRIALS+1]*5, [0]*4, [1.5]*5):
        with pytest.raises(ValueError):
            p.decode({**counts, -5: invalid})
    del counts[-3]
    with pytest.raises(ValueError):
        p.decode(counts)
