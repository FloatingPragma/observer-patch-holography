"""Coherent comparison of a single bridge against an electric wait."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import local_join as j


def _labels(x):
    np.testing.assert_allclose(x, x.conj().T, atol=1e-10, rtol=0)
    return np.linalg.eigh(x)


def response(U, V, W, joined_price_operator, isolated_price_operator, *, counts=(1,)):
    """Price the impulse U V - V W. W can also be the full bypass with W V."""
    q, a = _labels(joined_price_operator)
    e, b = _labels(isolated_price_operator)
    z, w = np.exp(-1j * q), np.exp(-1j * e)
    m = len(e)
    eye = np.eye(m)
    bypass = V @ W if W.shape == eye.shape else W @ V
    np.testing.assert_allclose(V.conj().T @ V, eye, atol=1e-10, rtol=0)
    np.testing.assert_allclose(U @ a, a * z, atol=1e-9, rtol=0)
    np.testing.assert_allclose(bypass @ b, V @ b * w, atol=1e-9, rtol=0)
    chord = z[:, None] - w
    gap = np.min(abs(chord))
    if gap < 1e-10:
        raise ValueError("Check common lines and whole-turn aliases separately")
    if not counts or any(not isinstance(n, int) or n < 1 for n in counts):
        raise ValueError("Choose positive sweep counts")
    root = np.sqrt(len(counts))
    chords = np.stack([z[:, None] ** n - w**n for n in counts]) / root
    power = np.sum(abs(chords) ** 2, axis=0)
    if np.min(power) < 1e-20:
        raise ValueError("Chosen delays alias a cross phase")
    c = ((q[:, None] - e) / power) * chords.conj()
    norms = np.sqrt(np.sum(abs(c) ** 2, axis=(0, 2)))
    scale = int(np.ceil(norms.max()))
    # In the signal arm, store the isolated label coherently, then put
    # one visit versus a wait into a plus and minus flag. Only minus
    # overlaps the reference. The reference stores a padded row of c*.
    park = a.conj().T @ V

    def gram(y):
        t = y.reshape(-1, m)
        return t.conj().T @ t

    def record(y):
        return np.einsum("ik,kj->kij", y @ b, b.conj().T)

    padding = (a * np.sqrt(np.maximum(0.0, 1 - (norms / scale) ** 2))) @ park
    left = np.zeros((m, m), complex)
    right = padding.conj().T @ padding
    constructive = right.copy()
    for n, coeff in zip(counts, c, strict=True):
        joined = np.linalg.matrix_power(U, n) @ V
        off = np.linalg.matrix_power(W, n)
        isolated = V @ off if off.shape == eye.shape else off @ V
        signal = record((joined - isolated) / (2 * root))
        other = record((joined + isolated) / (2 * root))
        reference = np.einsum(
            "ik,kb,kj->bij", a, coeff.conj() / scale, park, optimize=True
        )
        left += gram(signal) + gram(other)
        right += gram(reference)
        constructive += gram(signal + reference) + gram(other)
    np.testing.assert_allclose(left, eye, atol=1e-10, rtol=0)
    np.testing.assert_allclose(right, eye, atol=1e-10, rtol=0)
    effect = constructive / 4
    correction = 4 * scale * (effect - eye / 2)
    check = V.conj().T @ joined_price_operator @ V - isolated_price_operator
    return dict(
        scale=scale,
        effect=effect,
        correction=correction,
        min_chord=float(gap),
        residual=float(np.linalg.norm(correction - check, 2)),
    )


def read(mounted=False):
    raw = Path(j.__file__).with_suffix(".json").read_bytes()
    data = json.loads(raw)
    if mounted:
        j.verify(j.read(True), data)
    s, a, v, words = j.setup()
    price, _, steps, wait, _ = j.controls(s, a, v)
    matrix, _ = j.span(s, v, words, steps)
    first = steps[1] @ steps[0]
    u, w = steps[2] @ first, wait @ first
    q, x = j.modes(u)
    k = (x * q) @ x.conj().T
    r = response(u, v, w, k, price)
    assert r["residual"] < 1e-9 and r["min_chord"] > 0.000702
    out = dict(
        manifest=data["manifest"],
        holders=data["holders"],
        local_join_sha256=sha256(raw).hexdigest(),
        unit=j.UNIT,
        scale=r["scale"],
        joined_angles=j.rates(q),
    )
    for name, rho in zip(("plus", "minus"), j.witness(matrix, price), strict=True):
        rate = np.trace(rho @ r["effect"]).real
        out[name] = dict(constructive=j.rates(rate), which_arm=j.rates(0.5))
    return out


verify = j.replay("plus", "minus", "joined_angles")

if __name__ == "__main__":
    j.f.e.cli(read, __file__, verify=verify)
