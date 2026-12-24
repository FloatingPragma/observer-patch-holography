"""Bounds for perturbed histories in normalized units on the two recorded releases."""

from fractions import Fraction as Q
from flint import fmpz_mat

from .dispersion import infer, interpolate, extrapolate
from .symbol import classify


def inverse_norm(book, order):
    """Undo row and column gains on the inverse Hankel matrix."""
    a = fmpz_mat([book[i : i + order] for i in range(order)])
    return max(
        sum(
            Q(int(abs(v.numerator)), int(v.denominator)) * 6 ** (i + j + 1)
            for i, v in enumerate(row)
        )
        for j, row in enumerate(a.inv().tolist())
    )


def forecast_bound(book, poly, start):
    h = [Q(1)]
    for _ in range(len(book) - start - 1):
        h.append(-sum(a * b for a, b in zip(reversed(h), reversed(poly[:-1]))))
    assert sum(map(abs, h)) < 42 and sum(map(abs, poly)) < 41
    prediction = extrapolate(book[:start], poly, len(book))
    return [Q(v, 6 ** (i + 1)) for i, v in enumerate(prediction)]


def certificate(data):
    a, b, zero, high, blank = data["books"]
    left, right = infer(a[:40]), infer(b[:40])
    for book, p in ((a, left), (b, right)):
        assert inverse_norm(book, 20) < 720 and sum(map(abs, p)) < 40
    assert inverse_norm(zero, 19) < 105
    eps = Q(1, 10**12)
    change = Q(3, 10**8)
    assert 720 * 40 * eps / (1 - 20 * 720 * eps) < change
    # Another exact system within epsilon of the same noisy observations
    # can be two epsilon from the nominal books.
    assert 720 * 40 * (2 * eps) / (1 - 20 * 720 * (2 * eps)) < 2 * change
    assert classify(2 * change) == classify()
    for book, target, alternative in ((zero, -3, 6), (high, 6, -3), (blank, None, -3)):
        y = [Q(v, 6 ** (i + 1)) for i, v in enumerate(book)]
        if target is not None:
            assert max(map(abs, y)) < 37
            assert y == forecast_bound(book, interpolate(left, right, target), 20)
        wrong = forecast_bound(book, interpolate(left, right, alternative), 20)
        assert max(map(abs, wrong)) < 400
        assert min(abs(x - y0) for x, y0 in zip(wrong[20:], y[20:], strict=True)) > Q(
            4, 5
        )
    for peak, bound in ((37, Q(1, 100)), (400, Q(1, 10))):
        assert (
            42 * (41 * eps + 20 * 7 * change * peak) / (1 - 42 * 20 * 7 * change) + eps
            < bound
        )
