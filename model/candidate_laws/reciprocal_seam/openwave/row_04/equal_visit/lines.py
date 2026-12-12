"""Separate sharp recoil and photon-number measurements on Level 1."""

from .acquire import HERE, chart, PINS
from scipy.linalg import eigh
import json
import numpy as np
import argparse


def pair_counts(a, b):
    # One or two in exactly one line. All other lines see the vacuum.
    scale = np.exp(-np.sum(abs(b) ** 2)) / 8
    return np.stack(
        [scale * abs(a - b) ** 2, scale * abs(a**2 - b**2) ** 2 / 2], axis=-1
    )


def decode(omega, cosine, weight, P):
    return 2 * omega * (P[:, 1] / P[:, 0]) / (3 * weight * (1 + cosine))


def experiment():
    t, C, A, _, strict, _ = chart(1)
    k, V = eigh((C.T @ C).toarray(), np.diag(A))
    assert min(np.diff(k)) > 0.05
    k, V = k[1:], V[:, 1:]
    theta = 2 * np.arcsin(np.sqrt(k) / 6)
    omega = 3 * np.sin(theta)
    R = np.exp(-1j * theta)
    records = []
    for edge, sign in strict.items():
        j = t.seams.index(edge)
        pulse = np.zeros(C.shape[0])
        pulse[j] = sign * 3
        flux = -C.T @ pulse / 3
        kick = V.T @ flux
        weight = kick**2
        assert min(weight) > 0
        q = kick / 3
        b = (omega * q + 1j * (kick - k * q / 6)) / np.sqrt(36 * omega)
        a = R * b
        signal = pair_counts(a, b)
        alt = np.sqrt(1 + k / (9 + k))
        planted = pair_counts(a * alt, b * alt)
        observations = []
        for counts in (signal, planted):
            decoded = decode(omega, R.real, weight, counts)
            observations.append(
                dict(
                    one=counts[:, 0].tolist(),
                    two=counts[:, 1].tolist(),
                    strength=decoded.tolist(),
                )
            )
        records.append(
            dict(
                owners=edge,
                kick_squared=weight.tolist(),
                observed=observations[0],
                control=observations[1],
            )
        )
    return dict(
        manifest_sha256=PINS[0], theta=theta.tolist(), k=k.tolist(), contacts=records
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    path = HERE / "lines.json"
    data = experiment()
    if p.parse_args().write:
        path.write_text(json.dumps(data, indent=2) + "\n")
    for r in data["contacts"]:
        v = r["observed"]
        print(
            r["owners"],
            min(v["two"]),
            max(v["two"]),
            max(abs(np.array(v["strength"]) - 1 / 54)),
        )
