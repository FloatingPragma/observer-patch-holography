"""One continuing echo on a five-write cycle, independently of the range decoder.

The first forward edge is visited on write one. Successive outward gaps
are in 1..4. Each is paired with its complement on the return. The final
outward edge repeats after five writes, so the first home write is
1 + 5L. At an interior relay the only other visit in those five writes
requires a stay. Each forced stay or swap is a scaled isometry, and the
untested spectators evolve unitarily. Test this on every incoming column
and coherence, including columns on which 1 -> 3 cannot fire.
"""

from itertools import combinations, permutations, product

import numpy as np

from . import wide_push as wide
from ...dynamics import Sector

N = 5


def basis(with_two):
    """One tag in a compensated word. Launch columns precede the local interchange."""
    path = list(range(N))
    word = [5, 3, 2 if with_two else 1, 1, 1]
    s = Sector(
        list(zip(path[:-1], path[1:], strict=True)),
        dict(enumerate(word)),
        [-2] * (N - 1),
    )
    assert set(s.electric) == {4 * (N - 1) / 108}
    before = sorted(set(permutations([5, 1, *word[2:]])))
    index = {w: i for i, w in enumerate(s.words)}
    launches = []
    for j in path:
        out = np.zeros((len(s.words), len(before)), complex)
        allowed = np.array([w[j] == 1 for w in before])
        for a, w in enumerate(before):
            if allowed[a]:
                out[index[w[:j] + (3,) + w[j + 1 :]], a] = 1
        launches.append((out, np.diag(allowed.astype(float))))
    return s, np.array(s.words) == 3, launches


def check_echo(case, phase, j, k, period=5):
    s, marker, launches = case
    v, projector = launches[j]
    heard = None
    # Compute actual support before forecasting the outward or return count.
    for t in range(1, 1 + period * (k - j) + 2):
        for i, slot in enumerate(phase):
            if (slot - phase[j]) % period == (t - 1) % period:
                # Exact dyadics. Through the return on this segment at most
                # 4L+2 turns act. The constant electric phase drops out.
                v = ((1 - 1j) * v + (1 + 1j) * v[s.swaps[i]]) / 2
        if heard is None:
            if np.any(v[marker[:, k]]):
                heard = t
                v = v * marker[:, k, None]
                np.testing.assert_array_equal(v.conj().T @ v, projector / 2 ** (k - j))
        elif np.any(v[marker[:, j]]):
            break
    assert heard == 1 + sum((phase[i + 1] - phase[i]) % period for i in range(j, k - 1))
    assert t == 1 + period * (k - j)
    front = v[marker[:, j]]
    np.testing.assert_array_equal(
        front.conj().T @ front, projector / 2 ** (2 * (k - j) + int(k < N - 1))
    )
    return t


def test_all_five_write_patterns_and_registered_windows():
    # Modulo the start of the sweep, all four-link calendars with distinct
    # times at adjacent links. Disjoint links may have the same time.
    patterns = {
        (0, *p) for p in product(range(5), repeat=3) if p[0] and p[0] != p[1] != p[2]
    }
    assert len(patterns) == 64
    layers = wide.calendar()[0]
    assert len(layers) == 5
    time = {edge: t for t, layer in enumerate(layers) for edge in layer}
    assert sorted(time) == list(range(wide.step.N - 1)) and sum(map(len, layers)) == 199
    for i in range(wide.step.N - N + 1):
        assert tuple((time[k] - time[i]) % 5 for k in range(i, i + N - 1)) in patterns
    for occupied in (False, True):
        case = basis(occupied)
        for phase in sorted(patterns):
            for j, k in combinations(range(N), 2):
                check_echo(case, phase, j, k)


def test_extra_wait_and_unconfirmed_home_hit():
    case = basis(False)
    phase = (0, 1, 0, 1)
    assert check_echo(case, phase, 0, 3, period=6) == 19
    assert check_echo(case, phase, 0, 1) == 6
    # Without the outward flag the never-departed amplitude survives.
    # The first-cycle unheralded rate can even equal the proper echo rate.
    s, marker, _ = case
    v = np.array([w == (3, 1, 1, 1, 5) for w in s.words], complex)
    rates = []
    for t in range(6):
        for j in range(4):
            if phase[j] == t % 5:
                v = (v + 1j * v[s.swaps[j]]) / (1 + 1j)
        z = v[marker[:, 0]]
        rates.append(np.vdot(z, z).real)
    assert rates == [1 / 2] * 5 + [1 / 8]
