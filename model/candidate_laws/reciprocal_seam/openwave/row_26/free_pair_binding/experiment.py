"""Two freely released neutral vacancies: binding and the signed relative-range reader."""
import argparse
import json
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ....electric import CHARGE_THIRDS, repair_terms, swap_term

HERE = Path(__file__).resolve().parent


def prepare(book):
    ring, hand = book["ring"], book["hand"]
    # Three colour representatives have equal electrical readings. They are
    # only transported during loading; none enters the measured sector.
    decode = {(0, 0): 0, (1, 0): 4, (1, -3): 5, (1, 1): 1}
    stock = {i: decode[(n, q)] for i, n, q in book["stocks"]}
    flux = {(i, j): f for i, j, a, b, rank, f in book["seams"]}
    before = stock.copy()
    for path in book["donor_paths"]:
        edges = list(zip(path, path[1:]))
        initial = stock.copy()
        for i, j in edges + edges[-2::-1]:
            edge = tuple(sorted((i, j)))
            sign = 1 if i < j else -1
            f = sign * flux[edge]
            term = swap_term(stock[i], stock[j], f)
            stock[i], stock[j] = term.left, term.right
            flux[edge] = sign * term.flux
        assert all(stock[i] == initial[i] for i in path[1:-1])
        assert (stock[path[0]], stock[path[-1]]) == (initial[path[-1]], initial[path[0]])
    assert [stock[i] for i in ring] == [0, 0] + [4] * (len(ring) - 2)
    assert {stock[i] for i in hand} == {0, 4}
    assert all(stock[i] == before[i] for i in hand)
    # Rotations of the vacancies to other launch positions cost no flux change.
    return [flux[tuple(sorted((i, j)))] * (1 if i < j else -1)
            for i, j in zip(ring, ring[1:] + ring[:1])]


def native(size, count, fields):
    words = list(combinations(range(size), count))
    index = {word: i for i, word in enumerate(words)}
    h2 = np.zeros((len(words), len(words)), dtype=int)  # twice material energy
    for j, word in enumerate(words):
        for a, f in enumerate(fields):
            b = (a + 1) % size
            left, right = [0 if site in word else 4 for site in (a, b)]
            (quiet,) = repair_terms(left, right, f)
            assert (quiet.left, quiet.right, quiet.flux) == (left, right, f)
            moved = swap_term(left, right, f)
            assert CHARGE_THIRDS[left] == CHARGE_THIRDS[right] == 0 and moved.flux == f
            if moved.left != left:
                other = tuple(sorted(set(word) ^ {a, b}))
                h2[j, j] += 16 + 1
                h2[index[other], j] -= 1
    assert np.array_equal(h2, h2.T)
    return index, h2


def comm(a, b):
    return a @ b - b @ a


def exact_scores(h, distance, index, size):
    # -2 [H,[H,D]] is the coefficient of displacement divided by
    # u=sin^2(t/2). Differencing the two parity arms and dividing by two
    # selects minus its off-diagonal entry, i.e. +2[H,[H,D]]_xy.
    c = 2 * comm(h, comm(h, np.diag(distance.astype(object))))
    scores = []
    for r in range(1, size // 2):
        values = set()
        for home in range(size):
            for step in (-1, 1):
                def address(offset):
                    target = (home + offset * step) % size
                    return index[tuple(sorted((home, target)))]
                values.add(c[address(r), address(r + 1)])
        assert len(values) == 1
        scores.append(values.pop())
    return scores


def finite_scores(h, dist, index):
    t = 1 / 64
    u = np.sin(t / 2) ** 2
    uop = expm(-1j * np.asarray(h, dtype=float) * t)
    reader = uop.conj().T @ np.diag(dist) @ uop
    # <D>_- - <D>_+ = -2 Re(reader_xy). Use the off-diagonal
    # entry to avoid cancellation between two numbers of order unity.
    return [-reader[index[(0, r)], index[(0, r + 1)]].real / u for r in (1, 2, 3)]


def release(h, dist, index):
    t = np.pi / 2  # first rising half-transfer of the independent reference
    matrix = np.asarray(h, dtype=float)
    start = index[(0, 1)]
    probability = abs(expm(-1j * t * matrix)[:, start]) ** 2
    values, vecs = np.linalg.eigh(matrix)
    independent = abs(vecs @ (np.exp(-1j * values * t) * vecs[start, :])) ** 2
    assert np.max(abs(independent - probability)) < 1e-12
    return dict(adjacent=float(sum(probability[dist == 1])),
                adjacent_other_homes=float(sum(p for pair, p in zip(index, probability)
                    if dist[index[pair]] == 1 and set(pair).isdisjoint((0, 1)))))


def run(book):
    fields = prepare(book)
    n = len(fields)
    assert n == 9
    _, one = native(n, 1, fields)
    assert all(one.diagonal() == 34) and all(one.sum(axis=0) == 32)
    index, h2 = native(n, 2, fields)
    distance = np.array([min(b - a, n - (b - a)) for a, b in index])
    adj = distance == 1
    assert np.array_equal(h2.diagonal(), np.where(adj, 34, 68))
    # Twice the parity contribution is a graph Laplacian. This certifies
    # positive semidefiniteness by a sum of squared amplitude differences.
    twice_parity = h2 - np.diag(np.where(adj, 32, 64))
    assert np.all(twice_parity - np.diag(twice_parity.diagonal()) <= 0)
    assert all(twice_parity.sum(axis=0) == 0)
    assert np.array_equal(twice_parity.diagonal(), np.where(adj, 2, 4))
    native_h = h2.astype(object) * Q(1, 2)
    independent_h = native_h + np.diag(adj.astype(int) * 17)
    newton = np.diag([Q(-1, int(r)) for r in distance])
    instruments = dict(native=native_h, no_contact=independent_h,
                       planted_attractive=independent_h + newton,
                       planted_repulsive=independent_h - newton,
                       native_plus_attractive=native_h + newton,
                       native_plus_repulsive=native_h - newton)
    controls = {}
    for name, h in instruments.items():
        scores = exact_scores(h, distance, index, n)
        target = dict(native=[17, 0, 0], no_contact=[0, 0, 0],
                      planted_attractive=[Q(1, 2), Q(1, 6), Q(1, 12)],
                      planted_repulsive=[Q(-1, 2), Q(-1, 6), Q(-1, 12)],
                      native_plus_attractive=[Q(35, 2), Q(1, 6), Q(1, 12)],
                      native_plus_repulsive=[Q(33, 2), Q(-1, 6), Q(-1, 12)])[name]
        assert scores == target
        finite = finite_scores(h, distance, index)
        assert max(abs(a - float(b)) for a, b in zip(finite, scores)) < 0.12
        controls[name] = dict(exact=[str(x) for x in scores],
                              first_pulse=[round(float(x), 9) for x in finite])
    mobility = {k: {a: round(b, 11) for a, b in release(h, distance, index).items()}
                for k, h in instruments.items() if k in ("native", "no_contact")}
    assert mobility["native"]["adjacent"] > 15 / 16 > mobility["no_contact"]["adjacent"]
    assert mobility["native"]["adjacent_other_homes"] > 0
    return dict(pair_words=len(index), ring=book["ring"], reference=book["hand"],
                release_flux_in_rim_order=fields,
                sharp_single_energy=17, lowest_single_energy=16, sharp_adjacent_pair_energy=17, sharp_separated_pair_energy=34,
                all_exposure_adjacent_floor="15/16", low_band=[16, 18],
                high_band=[32, 36], low_multiplicity=int(sum(adj)), high_multiplicity=int(sum(~adj)),
                translation_reflection_launches_per_step=n*2, signed_range_scores=controls,
                first_half_transfer=mobility)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="Mounted observations directory")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    book = json.loads((HERE / "enrolment.json").read_text())
    if args.archive:
        from .acquire import acquire
        assert acquire(args.archive) == book
    result = run(book)
    if args.verify:
        assert result == json.loads((HERE / "result.json").read_text())
        print("PASS: stock preparation, binding, 324 exact parity-launch scores and finite controls")
    else:
        print(json.dumps(result, indent=2))
