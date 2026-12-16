"""Check the surface memory against direct three-dimensional impulses."""

import numpy as np
import pytest

from .. import read
from . import memory, plate, returns


@pytest.fixture(scope="module")
def bank():
    patch = plate.apparatus()[2]
    return patch, memory.Reader(patch, 32)


def modular(sheet, steps, prime):
    """Evolve integer face impulses over a prime field. No surface elimination."""
    lap = sheet.lap.astype(np.int64)
    sixths = np.rint(6*sheet.area).astype(int)
    inverse = {n: 2*pow(3*int(n), -1, prime) % prime for n in set(sixths)}
    weight = np.array([inverse[n] for n in sixths], np.int64)[:, None]
    r = sheet.current.astype(np.int64)
    # E_t - E_{t-1} contracts the weighted face impulse with the receiver.
    u = weight*r % prime
    prev = np.zeros_like(u)
    out = [np.eye(2, dtype=np.int64)]
    for _ in range(steps):
        out.append((out[-1]-r.T @ u) % prime)
        prev, u = u, (2*u-prev-weight*(lap @ u)) % prime
    return np.array(out)


def test_tiny_winding_signal(bank):
    patch, observer = bank
    p = 65537
    short, long = [modular(plate.extend(patch, 32, volume=True, depth=d), 45, p)
                   for d in (32, 40)]
    for key, sign in read.LOAD.items():
        first, delta = observer.first_echo(sign, 32)
        assert first == (45 if key == "add" else 43)
        actual = (sign @ (short-long) @ sign) % p
        assert np.all(actual[:first] == 0)
        assert 0 < actual[first] == delta.numerator*pow(delta.denominator, -1, p) % p


@pytest.mark.parametrize("depth", [4, 9, 32])
def test_surface_history_and_resolvent(bank, depth):
    patch, reader = bank
    full = plate.extend(patch, 32, volume=True, depth=depth)
    native = returns.histories(full, 110)
    replay = reader.histories(110, depth)
    assert np.max(abs(replay-native)) < 1e-12
    rate = 1/256
    direct = returns.response(full, rate)
    for k, row in reader.slope(rate, depth).items():
        assert abs(row-direct[k]) < 2e-10


def test_infinite_depth_and_two_memories(bank):
    patch, reader = bank
    comparison = memory.distinguish(patch)
    assert [comparison[k][0] for k in read.LOAD] == [113, 110, 108]
    assert all(err > .001 for _, err in comparison.values())
    g = reader.g
    rate = 1/16
    q = memory.tail(g, rate, None)
    np.testing.assert_allclose(q+1/q, 2+g+4*rate/3, rtol=2e-15)
    for length in (4, 5, 16, None):
        coefficients = memory.kernel(g, 26, length)
        z = .15
        recovered = np.einsum("i,ijk->jk", z**np.arange(27), coefficients)
        tail = memory.tail(g, 9*(1-z)**2/z, length)
        assert np.max(abs(recovered-tail)) < 1e-14
    for d in (3, 0):
        with pytest.raises(ValueError):
            reader.first_echo((1, 0), d)
    with pytest.raises(ValueError, match="cannot reach"):
        reader.first_echo((0, 0), 32)
