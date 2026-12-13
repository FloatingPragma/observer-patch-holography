"""Does the charge see just an externally prescribed drive? Test a uniform launch."""

from math import comb, exp, sqrt, factorial
import numpy as np

from ...source import check_chart
from ...research.free_records.box import cli
from .flight import STEPS, CAP, step
from .vacuum import bank, compress


def measure(wave, mean, case, cap):
    f, _ = compress(wave, case)
    v = np.zeros((comb(2 * len(f) + cap, cap), 3, 2, 3), complex)
    v[0] = np.eye(3)[:, None, :]
    records = []
    power = tail = 0
    for k in range(len(f)):
        v, r, t = step(v, k, mean[k], f[k], cap)
        power += r
        tail += t
        eps = exp(power**2 / 2) * power ** (cap + 1) / sqrt(factorial(cap + 1)) + tail
        p = (abs(v) ** 2).sum(axis=0).transpose(1, 0, 2)
        np.testing.assert_allclose(p.sum(axis=1), 1, atol=1e-12, rtol=0)
        arms = [p[0], p[1], p.mean(axis=0)]
        uniform = np.array([a.mean(axis=1) for a in arms])
        if case != "joint":
            np.testing.assert_allclose(uniform, 1 / 3, atol=2 * eps + 1e-13, rtol=0)
        records.append(
            dict(
                count=k + 1,
                even=p[0].tolist(),
                odd=p[1].tolist(),
                means=uniform.tolist(),
                departures=(uniform - 1 / 3).tolist(),
                probability_error=2 * eps + eps**2,
            )
        )
    return records


def read(mounted=False):
    c = check_chart(mounted)
    wave, mean = bank(STEPS)
    results = {case: measure(wave, mean, case, CAP) for case in ("joint", "symmetric")}
    return dict(
        level1=c["manifest_sha256"],
        labels=[10, 11, 13],
        arms=["vacancies", "odd", "random_order"],
        cap=CAP,
        **results,
    )


if __name__ == "__main__":
    cli(read, __file__)
