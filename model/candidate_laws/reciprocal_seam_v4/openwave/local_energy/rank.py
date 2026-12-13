"""Two remote readings test whether the first exposure explains every later response."""

from itertools import product

import numpy as np

from ...source import check_chart
from ...research.free_records.box import cli
from ..joint_field import flight, histories, vacuum
from .contact import prepare, run


def oscillator(cap):
    wave, mean = vacuum.bank(2)
    support = wave[:2, 0, :].T
    q, r = np.linalg.qr(support)
    home = wave[1:, 2] @ q.conj()
    n = vacuum.oscillator(2, cap)[0]
    v = np.zeros((n, 3, 2, 6), complex)
    v[0] = prepare()[:, None, :]
    out = []
    for t in range(2):
        f = np.array([r[:, t], np.zeros(2, complex)])
        # k=0 always selects the same 10-11 contact. The other address is empty.
        v, _, _ = flight.step(v, 0, mean[t], f, cap)
        assert not v[:, 2].any()
        z = v[:, :, 0].reshape(n, -1)
        x = (z.conj() * (vacuum.field(home[t], cap) @ z)).real.reshape(n, 3, 6)
        out.append(x.sum(axis=(0, 1)))
    return np.array(out)


def integral(n, degree):
    # Analytic free propagation between the integrated dwell times. Response
    # columns of K are the inputs, with no calls to the oscillator solver.
    gram, means = histories.kernel(n)
    gram = gram[::2, ::2]
    local = list(histories.factors(1, False, degree))
    data = []
    for hops in product(local, repeat=n):
        if any(hops[t - 1][2] != hops[t][1] for t in range(1, n)):
            continue
        if hops[0][1] == 2:
            continue
        times = [h[0][0] for h in hops]
        data.append(
            (times, hops[-1][2], np.prod([h[3] for h in hops]) * prepare()[hops[0][1]])
        )
    x, addr, w = [np.array(z) for z in zip(*data, strict=True)]
    d = x / 18
    phase = -(d @ (1.5 + means[::2]))
    if n == 2:
        phase += d[:, 0] * d[:, 1] * gram[0, 1].imag
    w *= np.exp(1j * phase)[:, None]
    form = d @ gram[:-1, :-1] @ d.T
    diag = np.diag(form).real
    kernel = np.exp(form - (diag[:, None] + diag[None, :]) / 2) * (
        addr[:, None] == addr
    )
    np.testing.assert_allclose(
        (w.conj() * (kernel @ w)).sum(axis=0), 1, rtol=0, atol=1e-11
    )
    u = -1j * (d @ gram[-1, :-1])
    insertion = kernel * (u.conj()[:, None] + u[None, :])
    return (w.conj() * (insertion @ w)).sum(axis=0).real


def contrasts(y):
    diff = y[:, [0, 4]] - y[:, [1, 5]]
    det = float(np.linalg.det(diff))
    # All four raw means in a count can vary independently by epsilon.
    margin = 0.0001
    err = 2 * margin * abs(diff).sum() + 8 * margin**2
    return dict(
        home=y.tolist(),
        contrast=diff.tolist(),
        determinant=det,
        error_per_mean=margin,
        determinant_error=float(err),
    )


def read(mounted=False):
    c = check_chart(mounted)
    joint = oscillator(9)
    np.testing.assert_allclose(joint, oscillator(6), atol=1e-11, rtol=0)
    expected = np.stack([integral(t, 7) for t in [1, 2]])
    np.testing.assert_allclose(joint, expected, rtol=0, atol=1e-11)
    result = dict(manifest=c["manifest_sha256"], joint=contrasts(joint))
    for label, rule in [("midpoint", 0.5), ("echo", "echo"), ("held", "held")]:
        result[label] = contrasts(np.array([z["home"] for z in run(rule, [1, 1])]))
    return result


if __name__ == "__main__":
    cli(read, __file__)
