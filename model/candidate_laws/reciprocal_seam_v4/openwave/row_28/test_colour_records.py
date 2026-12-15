"""Level 202 routing, colour records, decoder capacity and transfer of the source."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, pairwise, product
import json

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ..row_19 import shared_pointer as pointer
from ..row_26 import mechanical_wall as wall, six_radii as six
from ..slice202 import guide_alias
from . import relay_capacity as relay

# Use the same supplier schedules, but a fixed exterior appropriate to six
# equal-charge colours. Nothing about archived colour populations is used.
LABELS = (1, 2, 3)
WORDS = list(product(LABELS, repeat=6))
ORDER = (1, 3, 0, 2, 4, 1, 3)


def prepared(path, priorities, word, right=False):
    links = list(pairwise(path))
    perm = np.argsort(priorities)
    model = Sector(
        [links[j] for j in perm],
        dict(zip(path, word, strict=True)),
        [j + 1 if right else j - 5 for j in perm],
    )
    assert [sorted(perm[list(k)]) for k in model.layers] == [[1, 3], [0, 2, 4]]
    assert all(u == model.fluxes[0] for u in model.fluxes)
    out = [model.exterior[model.owners.index(h)] for h in path]
    assert out == ([0, 0, 0, 0, 0, 6] if right else [6, 0, 0, 0, 0, 0])
    return model


def rows():
    # One count numerator per final word. The common denominator is 2^7.
    w = np.eye(729, dtype=complex)
    addresses = np.arange(729).reshape((3,) * 6)
    for j in ORDER:
        idx = addresses.swapaxes(j, j + 1).ravel()
        w = w + 1j * w[idx]
    exact = np.rint(w.real * w.real + w.imag * w.imag).astype(int)
    assert (exact.sum(0) == 128).all()
    return w, exact


def test_level_transfer():
    data = relay.chart()
    guide, *_ = guide_alias.setup()
    charges = np.zeros(len(guide["source_offsets"]), dtype=int)
    assert len(set(guide["source_offsets"])) == len(charges) == 2049
    for j in data["starts"]:
        slots = [j + 6, j + 7] if j == 1350 else [j - 2, j - 1]
        assert not charges[j : j + 6].any() and not charges[slots].any()
        charges[j : j + 6] = 1
        charges[slots] = -3
    flux = np.cumsum(charges)
    assert flux[-1] == 0 and np.max(abs(flux)) == 6
    for j in data["starts"]:
        m = prepared(
            guide["source_offsets"][j : j + 6],
            guide["priorities"][j : j + 5],
            (1,) * 6,
            j == 1350,
        )
        perm = np.argsort(guide["priorities"][j : j + 5])
        assert tuple(flux[j : j + 5][perm]) == m.fluxes[0]
        assert sum(x * x for x in m.fluxes[0]) == 55
    assert len(data["starts"]) == 47 and data["windows"] == 55
    # Check the two full layer operators on the first path, all 28 sectors.
    # Use orbit matrices rather than a special one-marker propagator.
    path = data["first_offsets"]
    direct, _ = rows()
    ideal = np.eye(729, dtype=complex)
    turn = [wall.turn(ideal, order) for order in (wall.A, wall.B)]
    seen = set()
    for start in combinations_with_replacement(LABELS, 6):
        model = prepared(path, data["priorities"], start)
        perm = [model.owners.index(h) for h in path]
        idx = np.array(
            [
                int(np.dot([w[k] - 1 for k in perm], 3 ** np.arange(5, -1, -1)))
                for w in model.words
            ]
        )
        seen.update(idx)
        u = []
        for order, matching in enumerate(model.layers):
            step = expm(-1j * model._generator(matching)) * np.exp(1j * 55 / 108)
            np.testing.assert_allclose(
                turn[order][np.ix_(idx, idx)], step, atol=2e-14, rtol=0
            )
            u.append(step)
        np.testing.assert_allclose(
            u[0] @ u[1] @ u[0],
            direct[np.ix_(idx, idx)] / (1 + 1j) ** 7,
            atol=2e-14,
            rtol=0,
        )
    assert seen == set(range(729))


def test_every_fixed_inventory():
    _, counts = rows()
    visible = counts.reshape((3,) * 6 + (729,)).sum(axis=3).reshape(243, 729)
    maximum = Counter()
    for labels in combinations_with_replacement(LABELS, 6):
        chosen = [i for i, w in enumerate(WORDS) if tuple(sorted(w)) == labels]
        block = visible[:, chosen]
        assert np.count_nonzero(block.sum(axis=1)) == len(chosen)
        kind = tuple(sorted((labels.count(j) for j in LABELS), reverse=True))
        maximum[kind] = max(maximum[kind], max((block * block).sum(0)))
        assert len(chosen) * max((block * block).sum(0)) <= 135 * 128**2 // 16
        if kind == (2, 2, 2):
            assert np.min(np.minimum(block[:, :, None], block[:, None, :]).sum(0)) == 4
    assert maximum == {
        (6, 0, 0): 16384,
        (5, 1, 0): 6144,
        (4, 2, 0): 3648,
        (4, 1, 1): 2496,
        (3, 3, 0): 5120,
        (3, 2, 1): 2304,
        (2, 2, 2): 1044,
    }
    assert F(135, 16) / F(19, 20) ** 2 < 10
    channels = counts[
        :, [i for i, w in enumerate(WORDS) if all(w.count(h) == 2 for h in LABELS)]
    ]
    assert channels.shape == (729, 90)
    # With access to the inverse coherent encoder *every* balanced output is available.
    matrix = rows()[0][
        :, [i for i, w in enumerate(WORDS) if all(w.count(h) == 2 for h in LABELS)]
    ]
    assert np.array_equal(matrix.conj().T @ matrix, 128 * np.eye(90))


def test_detector_and_matched_control():
    # Use the six-colour source reference and the initial pressure difference.
    change = pointer.regions.prepare(6)
    matcher = (1, 3)
    trial = json.loads(pointer.OUT.read_bytes())["trials"][pointer.PAIRS.index(matcher)]
    report = []
    for sign, key in ((1, "sum"), (-1, "difference")):
        _, rho = pointer.pointer(change, wall.WORDS, matcher, sign)
        assert pointer.pack(pointer.terminal(rho)) == trial[key]["matches"]

        # On a fresh trial, test 290's analogue using an isolated 12 visit at count 0.
        def odd(x, edge):
            return (1 - np.trace(x[six.SWAP[edge]]).real) / 2

        u = wall.turn(wall.turn(rho, (1,)).conj().T, (1,)).conj().T
        report.append(odd(rho, 1) + 2 * odd(u, 2))
    np.testing.assert_allclose(report[1] - report[0], 11 / 146, atol=1e-13)
