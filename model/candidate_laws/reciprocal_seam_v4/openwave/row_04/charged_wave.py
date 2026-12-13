"""Sharp charge and phase comparisons for a persistent signal on the dispersion guide."""

from math import pi, sqrt

import numpy as np

from ...research.free_records.box import cli
from ..row_30 import neutral_clock as neutral, waves

STOPS = (0, 1, 4, 19, 128, 1025)


def carrier(k):
    return np.kron(np.exp(1j * (pi + k) * np.arange(-2, 3))[:, None], np.eye(2)) / sqrt(
        5
    )


def observations(a, b):
    u = np.ones(10) / sqrt(10)
    initial = np.column_stack(
        [carrier(k) @ v for k in waves.PITCHES for v in waves.short.PROBES]
    )
    returns = abs((initial.conj() * (b @ a @ initial)).sum(axis=0)) ** 2
    flat = [float(abs(u @ g @ u) ** 2) for g in (b @ a, a @ b)]

    # Measure the enrolled signs and the equal / two-count difference
    # on all three rays, retaining every launch, at both clock parities.
    def sample(count):
        def stop(n):
            m = np.linalg.matrix_power(b @ a, n // 2)
            return (a @ m if n % 2 else m) @ initial

        x, y = stop(count), stop(count + 2)
        survival = abs((x.conj() * y).sum(axis=0)) ** 2
        neighbour = abs(np.diff(x, axis=0)) ** 2 / 2
        np.testing.assert_allclose(survival, returns, rtol=0, atol=2e-12)
        np.testing.assert_allclose(np.sum(abs(x) ** 2, axis=0), 1, rtol=0, atol=2e-12)
        return dict(
            count=count,
            minimum_sign_sum=float(neighbour.sum(axis=0).min()),
            minimum_odd_lag=float((1 - survival.max()) / 2),
            first_Z_sites=(abs(x[:, 0]) ** 2).tolist(),
            first_Z_signs=neighbour[:, 0].tolist(),
        )

    return dict(
        uniform=flat,
        returns=returns.reshape(-1, 3).tolist(),
        samples=[sample(n) for n in STOPS],
    )


def read(mounted=False):
    links = waves.wiring(mounted)
    settings = []
    for f in (-1, 0):
        ref, order, _ = waves.short.alternating(links, f, waves.PATH)
        a, b = neutral.layers(ref, order)
        settings.append(dict(f=f, **observations(a, b)))
    return dict(
        release=waves.step.s.RELEASE,
        manifest_sha256=waves.step.PIN,
        archive_sha256=waves.step.DIGEST,
        level=4,
        seed=waves.step.s.SEED,
        holders=list(waves.PATH),
        counts_per_sweep=2,
        rays=["Z", "X", "Y"],
        pitches=list(waves.PITCHES),
        settings=settings,
    )


if __name__ == "__main__":
    cli(read, __file__)
