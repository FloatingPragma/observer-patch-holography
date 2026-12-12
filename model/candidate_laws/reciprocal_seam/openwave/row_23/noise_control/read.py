"""Read the endpoint list, measured fringes and receiver masks. No field inputs."""

from pathlib import Path
import json

import numpy as np

HERE = Path(__file__).parent
T = 64


def fit(endpoints, selected, signs, fringes, unit):
    d = np.zeros((len(endpoints), 1 + max(map(max, endpoints))))
    for k, (a, b) in enumerate(endpoints):
        d[k, a], d[k, b] = 1, -1
    q = np.linalg.qr(d[:, 1:], mode="complete")[0][:, len(d[0]) - 1 :]
    if len(selected) != q.shape[1] or np.linalg.norm(d.T @ q) > 1e-10:
        raise ValueError("contacts do not span the closed currents")
    inv = np.linalg.inv(q[selected])
    i, j = np.triu_indices(len(selected), 1)
    expected = np.where(
        np.sum(d[np.array(selected)[i]] * d[np.array(selected)[j]], axis=1) > 0, -1, 1
    )
    if not np.array_equal(signs, expected):
        raise ValueError("opening orientation")

    def matrix(single, joint):
        diag = -np.log(np.array(single) / unit)
        x = np.diag(diag)
        x[i, j] = x[j, i] = (
            0.5
            * np.array(signs)
            * (-np.log(np.array(joint) / unit) - diag[i] - diag[j])
        )
        return inv @ x @ inv.T

    x, y = [matrix(*a) for a in fringes]
    if np.linalg.eigvalsh(x)[0] < 1e-6:
        raise ValueError("unresolved line")
    cosine = np.linalg.solve(x, y) * 0.5 - np.eye(len(x))
    if np.linalg.norm(cosine - cosine.T) > 1e-6:
        raise ValueError("incompatible losses")
    c, v = np.linalg.eigh((cosine + cosine.T) / 2)
    if min(c) < 0.5 - 1e-6 or max(c) >= 1:
        raise ValueError("outside the one-record branch")
    phi = np.arccos(c)
    return (
        q @ v,
        phi,
        np.diag(v.T @ x @ v),
        np.linalg.norm(inv, 2),
        np.linalg.eigvalsh(x)[0],
    )


def optical(basis, phi, loss, pairs):
    """Free electric impulse in units of one sharp transfer and loss of one quiet arm."""
    a = basis[pairs]
    n = np.arange(T + 1)[:, None]
    forces = np.cos((n + 0.5) * phi) / np.cos(phi / 2) - 1
    impulse = np.eye(len(pairs)) + np.einsum("ik,tk,jk->tij", a, forces, a)
    echo = ((1 - np.cos(n * phi)) / (1 - np.cos(phi)) * loss) @ (a * a).T
    return impulse, echo


def integral(impulse, sender, listener, cycles, lag=0):
    # A writer at constant address is read after two ticks. For complementary
    # square waves compare the whole difference waveform from its first edge.
    times = np.arange(0, T, T // (2 * cycles)) if cycles else np.array([0])
    weights = 2 * (-1) ** np.arange(len(times))
    weights[0] = 1
    ages = (T if cycles else 2) - times + lag
    summed = impulse[:, listener, sender].cumsum()
    return weights @ summed[ages - 1]


def contrast(data, denom):
    x, p, m = np.array(data).T / denom
    z = 2 * x - 1 + 1j * (m - p)
    if min(abs(z)) < 0.1:
        raise ValueError("weak conditional fringe")
    return z


def read(d):
    result = {}
    for name, bank in d["cases"].items():
        basis, phi, loss, inv, smin = fit(
            d["endpoints"], d["selected"], d["signs"], bank["fringes"], d["denominator"]
        )
        pulse, echo = optical(basis, phi, loss, d["pairs"])
        rows = []
        for i, (key, raw) in enumerate(zip(d["settings"], bank["masks"], strict=True)):
            a, b, r = key
            z = contrast(raw, d["denominator"])
            factor = integral(pulse, a, b, r)
            angle = -np.angle(z[1] / z[0])
            theta = angle / (2 * factor)
            if i == 0:
                anchor = theta
            expected = 2 * anchor * factor
            summed = np.sum(pulse[: T if r else 2, b, b])
            # Complementary profiles add to a single constant writer.
            common = summed + np.sum(pulse[: T if r else 2, b, a])
            predicted = np.exp(
                -echo[T if r else 2, b]
                - 1j * anchor * (common + np.array([-factor, factor]))
            )
            rows.append(
                dict(
                    setting=key,
                    prediction=expected,
                    observed=angle,
                    theta=theta,
                    visibility=abs(z[0]),
                    max_complex_error=max(abs(z - predicted)),
                    lag_error=abs(2 * anchor * integral(pulse, a, b, r, 1) - angle),
                    changed_error=abs(expected - angle * 1.05),
                )
            )
        scales = loss / np.tan(phi / 2)
        result[name] = dict(
            arms=rows,
            noise_interval=[min(scales) / anchor, max(scales) / anchor],
            lam_min=smin,
            inverse_norm=inv,
            max_complex_error=max(a["max_complex_error"] for a in rows),
            max_gain_error=max(abs(a["theta"] / anchor - 1) for a in rows),
            theta=anchor,
        )
    return result


if __name__ == "__main__":
    print(json.dumps(read(json.loads((HERE / "records.json").read_text())), indent=2))
