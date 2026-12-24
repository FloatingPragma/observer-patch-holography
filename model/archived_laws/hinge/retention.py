"""Integer certificate for the released Hinge pair. Run as a module in the repository."""
import numpy as np

from . import law
from .screen import Screen


def hops(mesh, starts):
    """Unweighted distances from the stated detector cells."""
    queue = list(starts)
    distance = np.full(mesh.n_homes, -1, dtype=np.int64)
    distance[queue] = 0
    for i in queue:
        for j in mesh.across[i]:
            if distance[j] < 0:
                distance[j] = distance[i] + 1
                queue.append(j)
    assert np.all(distance >= 0)
    return distance


def inner(x, y):
    """Object arrays here contain Python integers. Never take a float dot product."""
    s = np.sum(x * y)
    assert type(s) is int
    return s


def exceeds(x, y, num, den):
    """Require x . y / (sqrt(2) ||x||) > num / den."""
    xy = inner(x, y)
    assert xy > 0 and den**2 * xy**2 > 2 * num**2 * inner(x, x)


def tail_bound(v, w, outside, permille):
    """On span(v,w) bound the norm ratio of the tail by permille/1000."""
    def margin(a, b):
        return permille**2 * inner(a, b) - 1000**2 * inner(a[outside], b[outside])

    vv, vw, ww = margin(v, v), margin(v, w), margin(w, w)
    assert vv > 0 and vv * ww > vw**2


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions for this certificate")
    mesh = Screen(5)
    signs, _, _ = law.settle(mesh, law.opening(mesh, 321))
    blank, (h, _), base = law.settle(mesh, signs)
    assert not len(h) and np.all(base == 3)
    opening = blank.copy()
    assert mesh.across[0, 0] == 1024 and mesh.back[0, 0] == 2
    opening[0, 0] *= -1
    opening[1024, 2] *= -1
    final, (h, _), release = law.settle(mesh, opening)
    assert np.array_equal(final, blank) and len(h) == 1
    assert np.array_equal(np.flatnonzero(release - base), [0, 1024])
    assert release[0] == release[1024] == 4
    # Toggle each side of the root ring with the other repairs left in place.
    ring, slots = np.nonzero(mesh.homes == 0)
    assert len(ring) == 5
    for seed in (321, 881):
        busy = law.opening(mesh, seed)
        ref, (before, _), counts = law.settle(mesh, busy)
        assert len(before) > 1
        for i, lane in zip(ring, slots):
            j, back = mesh.across[i, lane], mesh.back[i, lane]
            changed = busy.copy()
            changed[i, lane] *= -1
            changed[j, back] *= -1
            alt, (after, _), other = law.settle(mesh, changed)
            assert np.array_equal(alt, ref)
            delta = len(after) - len(before)
            assert abs(delta) == 1
            key = np.zeros_like(counts)
            key[[i, j]] = delta
            assert np.array_equal(other - counts, key)
            x, y = law.start(mesh, counts), law.start(mesh, other)
            z = law.start(mesh, key)
            for _ in range(8):
                x = law.step(mesh, ref, x)
                y = law.step(mesh, alt, y)
                z = law.step(mesh, ref, z)
                assert np.array_equal(y - x, z)
    distance = hops(mesh, [0, 1024])
    assert [int(sum(distance <= r)) for r in (4, 8, 12)] == [34, 106, 218]
    remote = np.array([256, 5120, 512, 2304])
    assert distance[remote].tolist() == [62, 63, 62, 63]
    images = hops(mesh, remote) <= 2

    def swap(x):
        return (signs * x)[mesh.across, mesh.back]

    # A is the sum of the signed incoming words for a uniform triplet launch.
    def A(v):
        return (-signs * v[mesh.across]).sum(axis=1)

    def L(v):
        return -A(A(v))

    for hand in (1, -1):
        p = (release - base).astype(object)
        p[1024] *= hand
        b = L(p)
        assert inner(p, p) == 2 and inner(b, b) == (28 if hand == 1 else 32)
        # Verify the two-tick second difference identity away from launch.
        x = law.start(mesh, p)
        y = law.start(mesh, b)
        history = [x]
        for _ in range(4):
            history.append(law.step(mesh, signs, history[-1]))
        for _ in range(2):
            y = law.step(mesh, signs, y)
        assert np.array_equal(18 * history[2] - 81 * x - history[4], 4 * y)

        # Exact search for a trial vector. Only the checks below need to succeed.
        prior, f = p, b - 3 * p
        for _ in range(1, 120):
            prior, f = f, 2 * (L(f) - 3 * f) - 9 * prior
        g = A(f)
        F, G = inner(f, f), inner(g, g)
        assert F > 0 and 0 < G < 9 * F and inner(f, g) == 0
        assert 6189 * F < 1000 * G < 6190 * F
        # Both rotated launches and their filtered launches are supported here.
        assert 10**14 * inner(f[images], f[images]) < F
        residual = F * A(g) + G * f
        assert 4 * inner(residual, residual) * 10**20 < 9 * F * G * (9 * F - G)
        exceeds(f, p, 397, 1000)
        exceeds(f, 4 * b, 109 * 9 if hand == 1 else 149 * 9, 100)
        u, v = law.start(mesh, f), law.start(mesh, g)
        su, sv = swap(u), swap(v)
        for radius, cap in ((4, 383), (8, 159), (12, 61)):
            tail_bound(u, sv, distance > radius, cap)
            tail_bound(v, su, distance > radius, cap)
        print("verified signed launch", hand, "on", mesh.n_homes, "homes")


if __name__ == "__main__":
    check()
