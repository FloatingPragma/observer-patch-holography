"""Check identities used in the detector comparison without an external date."""

from cmath import exp
from itertools import product
from math import ceil, cos, fsum, log2, pi, sin, sqrt


def purity(k, n, times):
    """Sum the two Haar contractions on the full label space before reducing."""
    a, b = 2**k, 2 ** (n - k)
    size = a * b
    frequencies = [
        fsum((1 + (j + 0.5) / n) * z for j, z in enumerate(bits))
        for bits in product((1, -1), repeat=k)
    ]
    phases = [[exp(-1j * t * f) for f in frequencies] for t in times]
    mean_purity = 0j
    for i, j in product(range(a), repeat=2):
        coherence = sum(row[i] * row[j].conjugate() for row in phases) / len(times)
        for u, v in product(range(b), repeat=2):
            # E[psi_iu conj(psi_ju) psi_jv conj(psi_iv)]
            first, second = (i, u), (j, v)
            left, right = (j, u), (i, v)
            count = int((first, second) == (left, right)) + int(
                (first, second) == (right, left)
            )
            mean_purity += count * abs(coherence) ** 2 / (size * (size + 1))
    traces = [
        abs(sum(x * y.conjugate() for x, y in zip(p, q, strict=True))) ** 2
        for p, q in product(phases, repeat=2)
    ]
    prediction = (fsum(traces) / len(traces) - 1) / (size + 1)
    assert abs(a * mean_purity - 1 - prediction) < 2e-11


def sign_detector():
    """Two nonorthogonal rank-one templates. Test K/(K+lambda I) directly."""
    for angle, regularizer in product((0.0, 0.1, 0.7, pi / 2), (0.02, 0.2, 1)):
        c, s = cos(angle), sin(angle)
        x, y, z = 1 + c * c, c * s, s * s
        det = (x + regularizer) * (z + regularizer) - y * y
        xx = 1 - regularizer * (z + regularizer) / det
        xy = regularizer * y / det
        zz = 1 - regularizer * (x + regularizer) / det
        for alpha in (0, angle, 1.3, 2.7, pi / 2):
            p, q = cos(alpha), sin(alpha)
            acceptance = p * p * xx + 2 * p * q * xy + q * q * zz
            masses = p * p, (p * c + q * s) ** 2
            assert -1e-12 <= acceptance <= 1 + 1e-12
            assert max(masses) / (1 + regularizer) <= acceptance + 1e-12
            assert acceptance <= sum(masses) / regularizer + 1e-12


def window():
    for n in (64**3, 128**3, 256**3):
        length = round(n ** (1 / 3)) - 32
        m = length * sqrt(n)
        k = ceil(log2(m) / 2)
        assert 1 <= 4**k / m < 4
        assert -0.51 < k - 5 * log2(n) / 12 < 1
        for u in (0.5, 1.0, 16, 64, 2 * (length + 32)):
            assert (u / pi + 2) * (n / (32 * u) + 1) < n / 4
        # Uniform product amplitudes for the flipped check. Both dates in range.
        t = 32
        if 3 * t > length + 32:
            continue
        for j in (1, n // 3, n):
            g = 1 + (j - 0.5) / n
            diff = (3 * g - 1 / n) * t - (g - 1 / n) * 3 * t
            assert abs(diff - 2 * t / n) < 1e-12
        distance = sqrt(1 - cos(2 * t / n) ** (2 * n))
        assert 0 < distance <= 2 * t / sqrt(n) + 1e-8
        print(
            n,
            "grid cost in extra cells",
            k,
            "flipped label distance",
            round(distance, 6),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for n in range(2, 7):
        for k in range(1, n + 1):
            purity(k, n, [32.1, 32.5, 34.75, 41.1])
    sign_detector()
    window()
    print("Contractions, two-template effect, rates and time ambiguity passed.")
