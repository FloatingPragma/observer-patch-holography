"""Predict the change of the global price from one contact on stopped copies."""

from math import factorial, comb
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...research.free_records.box import cli
from ...source import check_chart
from ..joint_field import flight
from ..joint_field.vacuum import bank, field, modes, CHI, G, J

TARGET = Path(__file__).parent.parent / "joint_field" / "energy.json"


def end(v, detuning, magnetic, forward, terms=12):
    """First axis compressed oscillators. Second axis centre/active tip only."""

    def act(f, u):
        return (f @ u.reshape(len(u), -1)).reshape(u.shape)

    p = v[:, ::-1].copy()
    p[:, 1] *= -1
    current = -1j * G * p
    diag = v.copy()
    diag[:, 1] *= -1
    acceleration = 2 * G * (G * diag - act(detuning, v[:, ::-1]))

    # Integrals of sin(2wt)/2w and (1-cos(2wt))/(2w)^2 from 0 to 1.
    delta = np.zeros_like(v)
    for j in range(terms - 1, -1, -1):
        z = 4 * (G**2 * delta + act(detuning, act(detuning, delta)))
        delta = (
            current / float(factorial(2 * j + 2))
            + forward * acceleration / float(factorial(2 * j + 3))
        ) - z

    def mean(left, right):
        return (left.conj() * right).sum(axis=(0, 1)).real

    variable = act(magnetic, v)
    return mean(variable, delta), mean(v, delta), mean(v, variable)


def compute(cap):
    wave, mu = bank(4)
    _, _, _, _, _, _, _, rotation, _ = modes()
    prev = wave[0] * rotation.conj()
    # Unused modes are in the vacuum and drop out of these linear matrix elements.
    basis, r = np.linalg.qr(wave[:-1, :2].reshape(8, -1).T)
    electric = r.T.reshape(4, 2, 8)
    v = flight.launch(comb(8 + cap, cap))[:, :, :, 1]
    rows = []
    for k in range(4):
        j = k % 2
        active = [0, 1 + j]
        det = field(CHI * J * electric[k, j], cap).tocsr()
        det.setdiag(det.diagonal() + CHI * J * (mu[k, j] + J / 2))

        def reading(vec, offset):
            op = field(vec @ basis.conj(), cap).tocsr()
            op.setdiag(op.diagonal() + offset)
            return op

        before = reading(wave[k, j] - prev[j], mu[k, j] - mu[max(k - 1, 0), j])
        incoming = end(v[:, active], det, before, 1)
        spare = v[:, 2 - j]
        incoming_field = (
            incoming[2] + (spare.conj() * (before @ spare)).sum(axis=0).real
        )
        v, _, _ = flight.step(v, k, mu[k], electric[k], cap)
        after = reading(wave[k + 1, j] - wave[k, j], mu[k + 1, j] - mu[k, j])
        outgoing = end(v[:, active], det, after, -1)
        prev = wave[k]

        # Occupancy at the inactive tip also contributes to the marginal field mean.
        def fullmean(data, state, op):
            old = data[2]
            spare = state[:, 2 - j]
            return old + (spare.conj() * (op @ spare)).sum(axis=0).real

        values = {}
        for name, extract in [("strict", np.mean), ("erased", lambda x: x[0])]:
            a, b = [float(CHI * J * extract(side[0])) for side in (incoming, outgoing)]
            values[name] = dict(
                incoming=a,
                outgoing=b,
                change=b - a,
                product=float(
                    CHI
                    * J
                    * (
                        extract(outgoing[1]) * extract(fullmean(outgoing, v, after))
                        - extract(incoming[1]) * extract(incoming_field)
                    )
                ),
            )
        rows.append(values)
    return rows


def read(mounted=False):
    info = check_chart(mounted)
    raw = TARGET.read_bytes()
    target = json.loads(raw)
    assert info["manifest_sha256"] == target["manifest"]
    small = compute(6)
    final = compute(8)
    worst = 0
    for k, row in enumerate(final):
        for name, values in row.items():
            want = target["arms"][name][k]["residual"]
            worst = max(worst, abs(values["change"] - want))
            for fieldname in values:
                assert abs(values[fieldname] - small[k][name][fieldname]) < 5e-8
    assert worst < 5e-9
    return dict(
        manifest=target["manifest"],
        archive=info["archive_sha256"],
        reference=sha256(raw).hexdigest(),
        caps=[6, 8],
        visits=final,
        maximum_difference=worst,
    )


if __name__ == "__main__":
    cli(read, __file__)
