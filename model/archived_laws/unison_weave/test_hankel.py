from itertools import permutations, product
import json

import numpy as np
from scipy.linalg import qr

from ..chime import ports, sphere
from ..unison import candidate, versions
from . import algebra, hankel, law


def test_modular_minors_and_missing_control():
    assert tuple(law.FACE) == algebra.FACE
    assert algebra.PRIME == 101
    assert (algebra.ROOT, algebra.Z, algebra.TWIST, algebra.I) == (45, 5, 9, 10)
    minors = []
    for order in permutations(algebra.FACE):
        certificate = hankel.certificate(order)
        assert certificate['rank'] == 24
        minors.append(certificate['determinant'])
    assert minors == [4, 35, 93, 54, 88, 70]
    assert len(hankel.pivots(hankel.coefficients([0, 0, 0]))) == 5


def test_probability_matrix_against_pulse_implementation():
    # Five distinct nonzero angles in each sign sector. This is a
    # floating-point implementation check, separate from the exact proof.
    phases = .17 + np.arange(5)*2*np.pi/5
    centre = np.diag([1, 1, 1] + [np.exp(-1j*versions.THETA)]*2)
    unitaries = []
    for row in product(phases, repeat=3):
        u = centre
        for j, angle in zip((5, 1, 0), row):
            u = ports.pulse(j, angle) @ u
        unitaries.append(u)
    u = np.array(unitaries)
    states = u @ law.PLUS
    for view in law.TEST:
        effects = view.conj() @ u
        table = abs(effects @ states.T)**2
        assert np.linalg.matrix_rank(table, tol=1.e-9) == 24
        # Third write with the same basis and no intervening reset. Recover
        # the middle generators from sign probabilities only on one minor.
        rows = qr(table.T, pivoting=True, mode='economic')[2][:24]
        cols = qr(table[rows], pivoting=True, mode='economic')[2][:24]
        left, right = effects[rows], states[cols].T
        probs = np.array([abs(left @ v @ right)**2 for v in u])
        w = np.column_stack((np.ones(5), np.cos(phases), np.sin(phases),
                             np.cos(2*phases), np.sin(2*phases)))
        generators = hankel.identify(probs.reshape(5, 5, 5, 24, 24), [w]*3)
        base = left @ centre @ right
        for p, gen in zip((5, 1, 0), generators):
            derivative = left @ (1j * ports.H[p]) @ centre @ right
            np.testing.assert_allclose(gen @ abs(base)**2,
                                       2*(base.conj()*derivative).real, atol=1.e-10)


def test_legal_two_writes_and_no_swap_filter():
    faces = sphere.sphere(1).tolist()
    ranks = list(range(len(faces)))
    ranks[0], ranks[-1] = ranks[-1], ranks[0]
    info = dict(level=1, faces=faces, neighbors=sphere.adjacency(faces), ballots=ranks)
    info['partners'] = candidate.appointments(info)[0]
    visits, order, idx, port = law.setup(info)
    layers = sphere._layers(order, visits)
    assert [p for (i, j), p in zip(order, port[idx]) if i == 0] == [5, 1, 0]
    assert order.index((0, 16)) < order.index((16, 19))
    loads = np.ones(len(faces), dtype=np.uint8)
    loads[0], loads[19] = 2, 0
    words = []
    for t in range(2):
        check = loads.copy()
        signs = []
        for a, b in order:
            choice = int(check[a] > check[b])
            if t == 0 and (a, b) == (16, 19):
                choice = 0
            signs.append(choice)
            total = int(check[a]+check[b])
            x = total//2 + (choice & total)
            check[a], check[b] = x, total-x
        words.append(sphere._pass(loads, layers, np.array(signs, dtype=np.uint8)))
        np.testing.assert_array_equal(check, loads)
        if t == 0:
            assert tuple(loads[[0, 16, 19]]) == (2, 0, 1)
        else:
            assert np.all(loads == 1)
    # Home 16 swapped in the first write, so only 0 qualifies.
    np.testing.assert_array_equal(np.argwhere(hankel.events(words)), [[1, 0]])
    # Inserting a quiet opening disqualifies a longer unreset gap.
    quiet = np.full_like(words[0], 40)
    assert not hankel.events([quiet, *words]).any()


def test_archive_endpoints():
    manifest = json.loads((law.HERE/'manifest.json').read_bytes())
    seen = []
    for level, seed in law.BOOKINGS:
        key = f'L{level}-{seed}'
        folder = law.HERE/'records'/key
        info = json.loads((folder/'home.json').read_bytes())
        t, n = info['passes'], len(info['faces'])
        words = sphere._codes(info).reshape(n, t, 3).transpose(1, 0, 2)
        with np.load(folder/'versions.npz', allow_pickle=False) as book:
            hand = book['hand'][:t]
        mask = hankel.events(words)
        assert np.all(abs(hand[mask]) == 1)
        assert int(hankel.events(words, 3).sum()) == int(key in ('L2-9303', 'L2-17303'))
        seen.append((int(mask.sum()), int(mask[1:2].sum()), int((hand[mask] > 0).sum())))
        if key == 'L1-7302':
            row = hankel.trial(folder, manifest[key])
            assert row['first'] == [[2, 41]] and row['cases'] == 1
    assert seen == [(1, 1, 0), (0, 0, 0), (1, 0, 0), (0, 0, 0),
                    (4, 1, 1), (2, 1, 1), (6, 3, 3), (3, 1, 0)]
