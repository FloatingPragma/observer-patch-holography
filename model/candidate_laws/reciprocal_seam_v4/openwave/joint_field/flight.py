"""Four uninterrupted joint contacts. No position copy or intermediate field read."""

from math import exp, factorial, sqrt, comb
import json
from pathlib import Path

import numpy as np

from ....reciprocal_seam.electric import repair_terms
from ...source import check_chart
from ...research.free_records.box import cli
from .vacuum import bank, compress, field, G, J, CHI

STEPS = 4
CAP = 9
TERMS = 32
CASES = ("joint", "symmetric", "fresh", "mean")


def launch(n):
    # axes: field, lower at (10,11,13), spectator parity, sharp/strict launch
    v = np.zeros((n, 3, 2, 2), complex)
    v[0, 0, :, 0] = 1
    pair = repair_terms(6, 0)
    for t in pair:
        if t.collar == pair[0].collar:
            i = int(t.left != 5)
            assert t.flux == J * i
            v[0, i, :, 1] = sqrt(2) * float(t.amplitude)
    np.testing.assert_allclose((abs(v) ** 2).sum(axis=(0, 1)), 1, atol=2e-15, rtol=0)
    return v


def step(v, k, mu, f, cap):
    price = CHI * (J**2 + 2 * J * mu[:2])
    ops = [field(2 * J * CHI * vec, cap) for vec in f]
    j = k % 2 + 1
    other = 3 - j

    def apply(z):
        y = np.empty_like(z)
        y[:, 0] = G * (z[:, 0] - z[:, j])
        for i in (1, 2):
            y[:, i] = price[i - 1] * z[:, i] + (
                ops[i - 1] @ z[:, i].reshape(len(v), -1)
            ).reshape(z[:, i].shape)
        y[:, j] -= y[:, 0]
        y[:, other, 1] += 2 * G * z[:, other, 1]
        return y

    # Uniform operator-norm bound after projection, used only for the
    # exponential remainder. All angles are those of the original contact.
    r = 2 * J * CHI * max(np.linalg.norm(f, axis=1))
    bound = 2 * G + max(abs(price)) + 2 * r * sqrt(cap)
    tail = bound ** (TERMS + 1) / factorial(TERMS + 1)
    assert tail < 1e-13
    z = v
    for k in range(TERMS, 0, -1):
        z = v + (-1j / k) * apply(z)
    return z, float(r), float(tail)


def arms(p):
    return dict(
        sharp=p[:, 0].mean(axis=0).tolist(),
        strict=p[:, 1].mean(axis=0).tolist(),
        erased=p[0, 1].tolist(),
    )


def run(wave, mean, case, cap):
    f, home = compress(wave, case)
    v = launch(comb(f.shape[2] + cap, cap))
    cumulative = truncation = 0
    out = []
    for k in range(len(f)):
        v, rate, tail = step(v, k, mean[k], f[k], cap)
        cumulative += rate
        truncation += tail
        error = (
            exp(cumulative**2 / 2) * cumulative ** (cap + 1) / sqrt(factorial(cap + 1))
            + truncation
        )
        p = (abs(v) ** 2).sum(axis=0).transpose(1, 2, 0)
        np.testing.assert_allclose(p.sum(axis=2), 1, atol=1e-12, rtol=0)
        item = dict(
            count=k + 1,
            location=arms(p),
            cumulative_force=cumulative,
            vector_bound=error,
        )
        if home is not None:
            x = (field(home[k], cap) @ v.reshape(len(v), -1)).reshape(v.shape)
            value = (v.conj() * x).sum(axis=(0, 1))
            assert abs(value.imag).max() < 1e-12
            item["receiver"] = arms(value.real)
            item["receiver_bound"] = float(
                2
                * np.linalg.norm(wave[k + 1, 2])
                * (cumulative + sqrt(cumulative**2 + 1))
                * error
            )
        out.append(item)
    return out


def read(mounted=False):
    c = check_chart(mounted)
    earlier = json.loads(
        (
            Path(__file__).parents[2] / "research" / "observer_clock" / "receiver.json"
        ).read_bytes()
    )
    assert c == earlier["level1"] and earlier["trial"]["priorities"] == [32, 33]
    wave, mean = bank(STEPS)
    data = {case: run(wave, mean, case, CAP if case != "mean" else 1) for case in CASES}
    return dict(
        setup=c,
        source=earlier["trial"],
        order=[10, 11, 13],
        receiver=[0, 3],
        cap=CAP,
        terms=TERMS,
        mean_field=mean.tolist(),
        cases=data,
    )


if __name__ == "__main__":
    cli(read, __file__)
