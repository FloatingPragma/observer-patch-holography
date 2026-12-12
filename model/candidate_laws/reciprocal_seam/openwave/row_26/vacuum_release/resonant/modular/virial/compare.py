"""Which matched source can be treated as stationary over a finite release?"""

from fractions import Fraction as Q
import json

import numpy as np
from scipy.linalg import expm

from ...shell import bound
from ..stress.measure import work


def compare():
    run, digest, edges, H, P = work()
    B = H.sum(axis=0) - 52 * np.eye(10)
    odd = np.tile([1, -1], 5)
    even = np.ones(10)
    lower, hole = -2 * B[0, [1, 9]]
    target = lower / 5
    fraction = target / (lower + hole)
    stationary = fraction * (np.outer(odd, odd) - np.outer(even, even)) / 10
    local = np.zeros_like(stationary)
    local[0, 1] = local[1, 0] = -0.2
    times = [Q(0), Q(1, 2), Q(1)]
    # Use prefixes of one schedule at fixed exposure 2^-32 per appointment.
    error = float(2 * (bound()(times[2]) + 2 * bound(2**31)(times[1])))
    out = dict(
        run=run,
        source_sha256=digest,
        contacts=edges,
        collective_fraction=fraction,
        work=target,
        parity_error=error,
        material_error=9 * error,
    )
    for name, delta in [("collective", stationary), ("localized", local)]:
        for sign in (-1, 1):
            if name == "collective":
                vector = odd if sign == 1 else even
                rho = (
                    (1 - fraction) * np.eye(10) + fraction * np.outer(vector, vector)
                ) / 10
            else:
                rho = np.eye(10) / 10 + sign * delta / 2
            if sign == -1:
                low = rho
            else:
                np.testing.assert_allclose(rho - low, delta, atol=1e-14)
            np.testing.assert_allclose(np.diag(rho), 0.1)
            if np.linalg.eigvalsh(rho).min() < -1e-13:
                raise ArithmeticError("Unphysical preparation")
        samples = []
        for t in times:
            U = expm(-1j * float(t) * B)
            d = U @ delta @ U.conj().T
            np.testing.assert_allclose(np.diag(d), 0, atol=1e-13)
            energy = np.einsum("kij,ji->k", H, d).real
            np.testing.assert_allclose(energy.sum(), target, atol=1e-13)
            np.testing.assert_allclose(
                energy[:5], np.einsum("kij,ji->k", P, d), atol=1e-13
            )
            samples.append(energy)
        second = samples[2] - 2 * samples[1] + samples[0]
        if name == "collective":
            np.testing.assert_allclose(B @ delta, delta @ B, atol=1e-13)
            np.testing.assert_allclose(
                samples, [[target / 5] * 5 + [0] * 5] * 3, atol=1e-13
            )
        elif second[2] >= -2 * 9 * error:
            raise ArithmeticError("Contact 512–768 unresolved")
        out[name] = dict(
            contrasts=np.round(samples, 12).tolist(),
            second_difference=second.round(12).tolist(),
        )
    return out


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2))
