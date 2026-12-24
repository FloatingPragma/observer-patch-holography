"""Cross-check the contact theorem and the two controlled detector tests."""

from hashlib import sha256
import json

import numpy as np
import pytest

from ...chime import sphere
from ...unison.candidate import appointments
from . import blind, blind_check, crossed, intervals, quiet


def replay():
    """Independent scalar audit only. Compare every byte to the Collider transactions."""
    rng = np.random.default_rng(4286093)
    initial = np.array([0, 1, 1, 1, 1, 1, 2])[rng.integers(7, size=320)].tolist()
    faces = sphere.sphere(2).tolist()
    info = dict(level=2, faces=faces, neighbors=sphere.adjacency(faces),
                ballots=rng.permutation(320).tolist())
    visits, order, index, _, _ = appointments(info)
    settings = []
    for _ in range(91):
        a, b = rng.normal(size=(2, 480))
        settings.append((a > b)[index].astype(int).tolist())
        rng.normal(size=648)
        rng.normal(size=480)
    edges = [(i, j, visits[i].index(j), visits[j].index(i)) for i, j in order]
    sites = [(t, int(np.flatnonzero(index == e).item())) for t, e in crossed.SITES]
    assert ''.join(str(settings[t][e]) for t, e in sites) == crossed.ORIGINAL
    histories = {}
    for pattern in crossed.PATTERNS:
        loads = initial.copy()
        result = np.empty((320, 91, 3), np.uint8)
        for (t, e), value in zip(sites, pattern, strict=True):
            settings[t][e] = int(value)
        for t, row in enumerate(settings):
            assert 0 in loads and 2 in loads
            for (i, j, a, b), won in zip(edges, row, strict=True):
                x, y = loads[i], loads[j]
                u = (x+y+won)//2
                v = x+y-u
                result[i, t, a] = 27*x+9*y+3*u+v
                result[j, t, b] = 27*y+9*x+3*v+u
                loads[i], loads[j] = u, v
        assert 0 not in loads or 2 not in loads
        histories[pattern] = result
    return dict(info, partners=visits), histories


def test_all_transactions_and_first_change():
    data = json.loads((crossed.HERE/'crossed.json').read_bytes())
    info, records = replay()
    assert {k:sha256(v.tobytes()).hexdigest() for k, v in records.items()} == data['transactions']
    assert len(set(data['transactions'].values())) == 9
    for name, row in records.items():
        crossed.check_inputs(name, row)
    crossed.check_first(records)
    check_regions(info, records)
    records['1000'][78, 37, 1] ^= 1
    with pytest.raises(ValueError, match='first transaction'):
        crossed.check_first(records)
    records['1000'][78, 37, 2] = 0
    with pytest.raises(ValueError, match='wrong input'):
        crossed.check_inputs('1000', records['1000'])


def check_regions(info, records):
    histories = [records[s+'00'] for s in blind.BITS]
    masks = quiet.regions(info, histories)
    assert np.flatnonzero(masks['local']).tolist() == [648+433]
    blocked = {i for i in range(320) if any(
        not np.array_equal(h[i, :35], histories[0][i, :35]) for h in histories[1:])}
    assert len(blocked) == 60 and 78 not in blocked
    faces = np.array(info['faces'])
    results = json.loads((crossed.HERE/'quiet.json').read_bytes())['regions']
    for j in range(4):
        mask = masks[str(j)]
        left = [i for i in range(320) if i not in blocked]
        corners = set(faces.ravel())-set(faces[sorted(blocked)].ravel())
        edges = sum(k in left for i in left for k in info['partners'][i])//2
        assert len(corners) == results[str(j)]['corners'] == mask[:648].sum()//4
        assert edges == results[str(j)]['closes'] == mask[648:].sum()
        blocked |= {k for i in blocked for k in info['partners'][i]}


def test_no_metadata_or_future_in_field_input():
    table = np.zeros((4, 12, 15))
    table[:, -1, 0] = [3., 1., 0., -1.]
    for code, values in zip(blind.BITS, table, strict=True):
        assert blind.decode(values, table) == code
        assert blind.decode(values[:-1], table[:, :-1]) == '00'
    with pytest.raises(ValueError, match='window'):
        blind.decode(table[0, :-1], table)
    table[0, 1, 1] = np.nan
    with pytest.raises(ValueError, match='nonfinite'):
        blind.decode(table[1], table)


@pytest.mark.parametrize('lag', [-1, 1])
def test_shift_mixture_with_arbitrary_offsets(lag):
    rng = np.random.default_rng(1281)
    signals = rng.normal(size=(4, 8, 15))
    signals[:, 0] = 0.
    ids = np.array([3, 0, 3, 2, 1, 1, 2])
    nuisance = rng.normal(size=(7, 1, 15))+rng.normal(size=(1, 7, 15))
    mixtures = np.einsum('ij,jtk->itk', rng.normal(size=(7, 3)), signals[1:]-signals[0])
    nuisance += np.roll(mixtures, lag, axis=1)[:, :7] if lag < 0 else np.concatenate(
        [np.zeros((7, 1, 15)), mixtures[:, :6]], axis=1)
    result = blind_check.compare(signals, ids, nuisance, lag)
    assert abs(result['estimate']) < 1.e-10
    result = blind_check.compare(signals, ids, nuisance+signals[ids, :-1], lag)
    assert abs(result['estimate']-1.) < 1.e-10
    assert blind_check.compare(signals*0., ids, nuisance, lag) is None


def test_lower_bound_on_rotation():
    assert intervals.lower_motion([.1, .2], .15) == 0
    for a, b in ((.1, .3), (.7, .2), (0., 1.)):
        exact = abs(np.arcsin(np.sqrt(a))-np.arcsin(np.sqrt(b)))
        bound = intervals.lower_motion([a, a], b)
        assert exact-.001 < bound <= exact


def test_likelihood_cover_contains_all_direct_hits():
    # A two-contact hand with an interference term and one dark point.
    d = np.zeros(2, dtype=[('age', int), ('poly', complex, (3,)), ('high', complex)])
    d['age'] = [1, 2]
    d['poly'][0, 1], d['poly'][1, 0] = .5, .5j
    d['high'] = .5
    k = np.array([19, 170])
    ref = k/intervals.N
    depth = 6
    m = 2**depth
    cells = set(map(tuple, intervals.cover(d, k, ref, depth=depth)))
    assert 0 < len(cells) < m*m
    x, y = np.mgrid[:m, :m]*2*np.pi/m
    p = np.stack((.5+.5*np.cos(x-y), .5-.5*np.sin(2*y)), axis=-1)
    loss = intervals.log_likelihood(k, ref)-intervals.log_likelihood(k, p)
    hits = set(map(tuple, np.argwhere(loss <= np.log(200.))))
    assert hits and hits <= cells
