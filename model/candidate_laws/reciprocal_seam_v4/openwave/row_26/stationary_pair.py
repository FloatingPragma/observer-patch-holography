"""Two repeats determine all stationary sign rates on the five-holder guide."""

from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from . import contact_tensor as t

OUT = Path(__file__).with_suffix(".json")
GRID = np.arange(243).reshape((3,) * 5)
SWAP = [GRID.swapaxes(j, j + 1).ravel() for j in range(4)]
R = GRID.T.ravel()


def twice_step(v, root):
    """2 R A applied to columns, with root standing for the imaginary unit."""
    x, y = SWAP[::2]
    return (v[x] + v[y] - root * (v - v[x[y]]))[R]


def certificate(prime=257, root=16):
    """No opposite eigenvalues. Reduce Gaussian integers into a prime field."""
    assert prime > 243 and all(prime % d for d in range(2, int(sqrt(prime)) + 1))
    assert (root**2 + 1) % prime == 0 and prime <= 1009
    mat = np.eye(243, dtype=np.int64)
    traces = []
    coef = [1]
    for k in range(1, 244):
        mat = twice_step(mat, root) % prime
        traces.append(int(mat.trace()) % prime)
        # Newton's identities for the monic characteristic polynomial.
        num = sum(a * b for a, b in zip(coef, reversed(traces), strict=True))
        coef.append(-num * pow(k, -1, prime) % prime)
    x = coef
    y = [a * (-1) ** k % prime for k, a in enumerate(coef)]
    while y:
        q = x[0] * pow(y[0], -1, prime) % prime
        x = [(a - q * b) % prime for a, b in zip(x[: len(y)], y, strict=True)] + x[
            len(y) :
        ]
        while x and not x[0]:
            x.pop(0)
        if len(x) < len(y):
            x, y = y, x
    assert len(x) == 1
    return dict(
        prime=prime,
        imaginary=root,
        leading_traces=traces[:6],
        characteristic_sha256=sha256(json.dumps(coef).encode()).hexdigest(),
        gcd_degree=len(x) - 1,
    )


def predict(o, i):
    """Stationary readings. Coordinates in order from 291 to 480."""
    odd = np.array([o, o, (o + i) / 2, i, (o + i) / 2, i, o, o])
    energy = np.array([2 * o, 2 * o + i, o + 2 * i, 2 * o + i, 2 * o])
    pressure = np.array([0, i, o, 2 * o - i, 2 * o])
    return odd, energy, np.stack([pressure, pressure[::-1]])


def launch():
    _, x, y = t.c.score_clock.launches()
    z = (x + (-5 + 1j * sqrt(11)) * y / 6) / sqrt(20)
    return np.outer(z, z.conj()), (np.outer(x, x) + np.outer(y, y)) / 20


def read():
    ref, high, layers, _ = t.j.prepare()
    coherent, erased = launch()
    data = json.loads(t.OUT.read_bytes())
    settings = t.c.effects(), t.pulses(), t.survey.meter()
    base, control = t.reports(ref, layers, settings)
    rows = {}
    for key, rho in dict(
        reference=ref, coherent=coherent, erased=erased, odd_pair=high
    ).items():
        # Only these two early repeat probabilities enter the prediction.
        repeat = t.reg.f.st.src.repeat_effect(False)
        rep = np.array(
            [np.vdot(repeat, t.reg.f.st.src.o.region(rho, j, 2)).real for j in (0, 2)]
        )
        odd, energy, pressure = predict(*(3 - 4 * rep))
        measured = t.sb.run(rho, layers)
        _, _, q, m, k = measured
        assert abs(q - energy).max() < 1e-12
        assert abs(m[1:] + m[:-1]).max() < 1e-12
        assert abs((k[:2, :-1] + k[:2, 1:]) / 2 - pressure).max() < 1e-12
        assert abs(t.reg.channels(rho)[:, -3:].sum(axis=1) - odd).max() < 1e-12
        local, remote = t.reports(rho, layers, settings)
        gain = t.combine(local, base)
        loss = t.combine(remote, control)
        assert abs(gain - log(2) * (odd - 1 / 3) / 4).max() < 1e-12
        assert abs(gain + loss).max() < 1e-12
        E = np.arange(1, 4) * (t.reg.TICKETS @ (energy - np.array([2, 3, 3, 3, 2]) / 3))
        area = 2 * np.diff(E) / [3, 5]
        rows[key] = dict(
            two_repeats=t.pack(rep),
            odd=t.pack(odd),
            energy=t.pack(energy),
            pressure=t.pack(pressure),
            flux=t.pack((m[1] + m[0]) / 2),
            local=t.pack(gain),
            remote=t.pack(loss),
            rest=t.pack(E),
            shell_means=t.pack(area),
        )
    return dict(
        chart=data["chart"],
        tensor_sha256=sha256(t.OUT.read_bytes()).hexdigest(),
        proof=certificate(),
        unit=t.c.UNIT,
        trials=rows,
        proper_area=None,
        proper_pressure=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
