"""Direct terminal density checks and a controlled change within class labels."""

from functools import cache
from itertools import product
from pathlib import Path
import json

import numpy as np
import sympy as sp

from . import angular_caps as c

n = c.n
OUT = Path(__file__).with_suffix(".json")
ALT = sp.Matrix([[-5, 27, -42, 20]])
EPS = sp.Rational(1, 32768)
REF = c.BASE * c.SPLIT


@cache
def projectors():
    """Basis for each highest magnetic weight and its full spin projector."""
    # Work in ordinary three-letter words, never reporting the spin magnetic index.
    words = np.array(list(product(range(3), repeat=3)))
    position = words != 2
    k = position.sum(1)
    x = (words == 0).sum(1)
    out = []
    for count in range(4):
        for j in range(count, -1, -2):
            total = np.zeros((27, 27))
            for r in range((count - j) // 2, (count + j) // 2 + 1):
                allowed = (k == count) & (x == r)
                p = np.diag(allowed.astype(float))
                high = (
                    allowed[:, None]
                    & allowed[None, :]
                    & np.all(position[:, None] == position, axis=2)
                ).astype(float)
                high /= np.maximum(1, high.sum(1, keepdims=True))
                last = high if j == count else p - high
                total += last
            values, v = np.linalg.eigh(last)
            out.append((j + 1, v[:, values > 0.5], total))
    return out


def partial(singlet, region):
    """Trace the other six sites from a matrix acting on the determinant basis."""
    w, words, *_ = n.basis()
    kernel = singlet @ np.linalg.inv(w.T @ w)
    i = [n.LABELS.index(k) for k in region]
    label = words[:, i] @ np.array([9, 3, 1])
    env = np.delete(words, i, axis=1) @ (3 ** np.arange(6))
    # Only words with the same exterior contribute.
    idx = np.argsort(env)
    left = np.searchsorted(env[idx], env)
    count = np.searchsorted(env[idx], env, "right") - left
    u = np.repeat(np.arange(len(env)), count)
    v = idx[
        np.repeat(left, count)
        + np.arange(len(u))
        - np.repeat(np.cumsum(count) - count, count)
    ]
    values = np.sum((w @ kernel)[u] * w[v], axis=1)
    rho = np.zeros((27, 27), complex)
    np.add.at(rho, (label[u], label[v]), values)
    assert abs(np.trace(rho) - 1) < 2e-12
    return rho


def source(region, sign):
    (a, b), _, den = n.preparation()
    blank = (np.array(a, float) + 1j * np.array(b, float)) / (42 * den)
    if sign == 0:
        return blank
    re, im = n.sweep()
    f = (re + 1j * im) / 16
    w = n.basis()[0]
    gram = w.T @ w
    i = n.REGIONS.index(region) * 2
    d = (
        np.array(c.u.axes()["drive_for_unit_step"], float)[:, i : i + 2]
        @ np.array([113, -75])
        / 188
    )
    rho = blank.copy()
    for h, order in zip(d, (1, 3, 1j, 2j), strict=True):
        x = np.linalg.matrix_power(f, int(abs(order))) * (
            1 if np.isreal(order) else -1j
        )
        y = (x + np.linalg.solve(gram, x.conj().T @ gram)) / 2
        rho += sign * h * (y - np.eye(42) * np.trace(y) / 42) / 42
    return rho


def read(rho):
    values = []
    p = np.zeros(4)
    for d, basis, proj in projectors():
        eig = np.linalg.eigvalsh(d * basis.T @ rho @ basis)
        assert min(eig) > 0
        values.extend(eig)
        p[d - 1] += np.trace(proj @ rho).real
    assert abs(sum(values) - 1) < 2e-12
    entropy = float(-np.log(values) @ values)
    y = c.trial(p)
    return dict(
        p=p.tolist(),
        logical=entropy,
        a=y["a"],
        w=y["w"],
        dZ_from_angles=y["unresolved"] - float(c.common.PROBS @ c.common.SCORES),
        angular_rates=y["angular_rates"],
    )


def flag(sign):
    """Supplied option after the last crossing. Two Kraus operators, every run kept."""
    out = np.zeros((27, 27))
    for d, _, p in projectors():
        weight = float((1 + sign * EPS * ALT[d - 1] / REF[d - 1]) / 2)
        out += np.sqrt(weight) * p
    return out


def visit(first, second):
    ids = np.arange(27).reshape(3, 3, 3)
    return (np.eye(27) + 1j * np.eye(27)[ids.swapaxes(first, second).ravel()]) / (
        1 + 1j
    )


def monitored(region, sign):
    # The two internal doors follow the final crossing in either triple.
    x = visit(0, 2) @ visit(0, 1)
    before = x.conj().T @ partial(source(region, 0), region) @ x
    k = flag(sign)
    final = x @ k @ before @ k.conj().T @ x.conj().T
    freq = np.trace(final).real
    assert abs(freq - 0.5) < 1e-12
    return read(final / freq)


def report():
    results = {}
    for end in n.REGIONS:
        ref = read(partial(source(end, 0), end))
        arms = {}
        for name, sign in (("minus", -1), ("plus", 1)):
            undisturbed = read(partial(source(end, sign), end))
            changed = monitored(end, sign)
            for item in (undisturbed, changed):
                item["logical_change"] = item["logical"] - ref["logical"]
            arms[name] = dict(equal_volume=undisturbed, filtered=changed)
        results[end] = dict(blank=ref, **arms)
    return dict(
        release=n.reg.RELEASE,
        manifest_sha256=n.reg.DIGEST,
        holders=json.loads(n.OUT.read_bytes())["holders"],
        weights=list(map(int, ALT)),
        step=str(EPS),
        regions=results,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
