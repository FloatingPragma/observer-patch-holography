"""Direct signed swaps, contact recoil, joint Fourier labels and rate controls."""

from math import cos, exp, factorial, pi, sqrt

import numpy as np
from scipy.linalg import expm

from ....electric import swap_term
from . import weak_reaction as f


def test_return_the_ordered_slots_with_a_mobile_upper():
    # The canonical register reader maps every lower onto its parity seat.
    # Return the upper along the remaining path without changing the field.
    t = f.s.transfer
    for l, u in f.WORDS:
        seats = [0]*6
        seats[l], seats[u] = 5, 4
        field = t.stationary(l, (0, 2, 4))
        magnetic = [0]
        direction = (0, -1, 1)[l//2]
        site = l
        for k, block in enumerate((3, -4, 3)):
            sign = direction*(1 if block > 0 else -1)
            for _ in range(abs(direction*block)):
                edge = (site if sign == 1 else site-1) % 6
                end = (edge+1) % 6
                term = swap_term(seats[edge], seats[end])
                assert term.flux == sign*3
                field = tuple(v+term.flux*(i == edge) for i, v in enumerate(field))
                seats[edge], seats[end] = term.left, term.right
                site = (site+sign) % 6
            if k < 2:
                field, magnetic = t.CHART.step(field, magnetic)
        assert not any(magnetic) and field == t.stationary(l % 2, (0, 2, 4))
        assert seats[site] == 5 and site == l % 2
        while seats[(site+1) % 6] != 4:
            i = seats.index(4)
            term = swap_term(seats[i-1], seats[i])
            assert term.flux == 0 and term.left == 4 and term.right == 0
            seats[i-1], seats[i] = term.left, term.right


def test_each_exchange_against_physical_contacts_and_oscillator():
    n = f.s.DEGREE+1
    lower = np.diag(np.sqrt(np.arange(1., 40)), 1)
    pulse = expm(f.s.Z*(lower.T-lower))[:n, :n]
    for g, swap in f.SETTINGS:
        h, currents = f.operators(g, swap)
        direct = np.zeros((30, n, 30, n))
        laws = np.zeros((3, 30, n, 30, n), complex)
        for i, (l, u) in enumerate(f.WORDS):
            word = [0]*6
            word[l], word[u] = 5, 4
            price = f.s.EVEN if l % 2 == 0 else f.s.ODD
            direct[i, :, i] = np.diag(f.s.NU*np.arange(n)+price-2)
            for a in range(6):
                b = (a+1) % 6
                pair = {word[a], word[b]}
                if len(pair) == 1:
                    continue
                z = swap_term(word[a], word[b])
                moved = word.copy()
                moved[a], moved[b] = z.left, z.right
                j = f.WORDS.index((moved.index(5), moved.index(4)))
                rate = swap if pair == {4, 5} else g if 5 in pair else 1
                direct[i, :, i] += rate*np.eye(n)/2
                d = {3: pulse, -3: pulse.T, 0: np.eye(n)}[z.flux]
                direct[j, :, i] = -rate*d/2
                for m, stock in enumerate((5, 4, 5)):
                    if m != 2 or pair == {4, 5}:
                        direction = int(word[a] == stock)-int(word[b] == stock)
                        laws[m, j, :, i] = .5j*direction*rate*d
        np.testing.assert_allclose(h.toarray(), direct.reshape(h.shape), rtol=0, atol=2e-14)
        for j, reading in zip(currents, laws, strict=True):
            np.testing.assert_allclose(j.toarray(), reading.reshape(j.shape), rtol=0, atol=2e-14)


def test_conserved_joint_label_and_separate_moments():
    rng = np.random.default_rng(42)
    x = rng.normal(size=(30, 3))+1j*rng.normal(size=(30, 3))
    x /= np.linalg.norm(x)
    p = f.labels(x.ravel())
    scores = []
    for dl, du in ((2, 0), (0, 1), (0, 2), (2, 2)):
        shift = np.zeros_like(x)
        for a, (l, u) in zip(x, f.WORDS, strict=True):
            target = ((l+dl) % 6, (u+du) % 6)
            if target in f.WORDS:
                shift[f.WORDS.index(target)] = a
        scores.append(-np.vdot(x, shift).imag)
    np.testing.assert_allclose(p@f.LABELS, scores[:3], rtol=0, atol=1e-14)
    joint = np.array([np.sin(2*pi*(k+j)/3) for k in range(3) for j in range(6)])
    assert abs(p@joint-scores[3]) < 1e-14
    perm = [f.WORDS.index(((l+2) % 6, (u+2) % 6)) for l, u in f.WORDS]
    for g, swap in f.SETTINGS:
        h = f.operators(g, swap, degree=2)[0].toarray().reshape(30, 3, 30, 3)
        np.testing.assert_array_equal(h, h[perm, :, :, :][:, :, perm, :])


def test_measured_reactions_and_collision_channels():
    result = f.run()
    for j, pair in enumerate(result["controls"]):
        for row, expected in zip(pair, (cos(j*pi/3), np.sin(j*pi/3)), strict=True):
            assert sum(row) == f.TRIALS
            assert abs((row[1]-row[0])/f.TRIALS-expected) < f.sign_error()
    overlap = exp(-2*f.s.Z**2)
    d = 2*(1/24+f.s.NU*f.s.Z**2)
    exact = np.array([[-1, 0, 0, 0, 0, 0], [0, 0, 1, 0, 0, 0], [0, 1, -1, 1, 0, 1],
                      [overlap, 1, -1, -1, 1, 0], [0, 0, 0, -d, d, -d]])
    assert abs(np.linalg.det(exact[:, :5])+d) < 1e-14
    for row in result["runs"]:
        r = row["swap"]
        target = exact*r/4
        if not r:
            target[2, 2] = -.25
            target[3, [1, 3, 4]] = [.25, -.25, .25]
        np.testing.assert_allclose(f.decode(row["records"]), target, atol=row["error"], rtol=0)
        if r:
            assert row["singular_floor"] > .0169*r
            assert row["ratios"][2][1] < .001 < .99 < row["ratios"][4][0]
        else:
            assert row["singular_floor"] <= 0 and row["ratios"][4] is None
        assert row["ratios"][3][0] < 1 < row["ratios"][3][1]
        for bank in row["collisions"]:
            label = bank["label"]
            assert sum(bank["counts"]) == f.COLLISIONS
            for n, count in enumerate(bank["counts"][:-1]):
                if (n//3+n % 3-label) % 3:
                    assert count == 0
            for k, (lo, hi) in enumerate(bank["amplitudes"]):
                predicted = r/6*sqrt(2+2*overlap*cos(2*pi*(k-label)/3))
                assert lo <= predicted <= hi
                assert lo > .15*r if r else hi < .011


def test_coherent_tail_and_derivative_bounds():
    n = f.s.DEGREE+1
    assert (2*f.s.Z)**n/sqrt(factorial(n)) < 2e-17
    assert f.radius() < 7.7e-5
