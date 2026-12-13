"""A four-site contact test with independent one-tag calibration."""

import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ....reciprocal_seam.electric import CHARGE_THIRDS
from ..tie_code.study import source
from ..work.rule import exchange

A, B = (1 - 1j) / 2, (1 + 1j) / 2
PAIRS = list(combinations(range(4), 2))
D = (2, 3, 4)


def layer(labels, start, contact=1):
    """Build the conditional tie including every signed link and payment."""
    basis = list(combinations(range(4), len(labels)))
    u = np.eye(len(basis), dtype=complex)
    for edge in range(start, 3, 2):
        gate = np.zeros_like(u)
        for k, sites in enumerate(basis):
            word = dict(zip(sites, labels, strict=True))
            a, b = word.get(edge, 0), word.get(edge + 1, 0)
            if bool(a) == bool(b):
                gate[k, k] = contact if a else 1
                continue
            f = sum(CHARGE_THIRDS[label] for x, label in word.items() if x <= edge)
            out = exchange(a, b, f, 9 - f * f)
            assert out.admitted
            moved = tuple(sorted(set(sites) ^ {edge, edge + 1}))
            g = sum(
                CHARGE_THIRDS[label]
                for x, label in zip(moved, labels, strict=True)
                if x <= edge
            )
            assert (out.term.flux, out.reserve) == (g, 9 - g * g)
            gate[k, k] = A
            gate[basis.index(moved), k] = B
        u = gate @ u
    np.testing.assert_allclose(u.conj().T @ u, np.eye(len(u)), atol=1e-14)
    return u


def ratio(x, y):
    """Recover x/y by terminal relative quadratures, retaining all other arms."""
    re = (abs(y + x) ** 2 - abs(y - x) ** 2) / 4
    im = (abs(y - 1j * x) ** 2 - abs(y + 1j * x) ** 2) / 4
    return (re + 1j * im) / abs(y) ** 2


def single(label, t):
    h = 0.5 + 1j * t
    w = (h - 1 - 1j) / h
    z = (h - 1) * (h - 1 - 1j) / (h * (h - 1j))
    x = np.array([1, w, z, z * w])
    x = x / np.linalg.norm(x)
    measured_w = ratio(x[1], x[0])
    recovered = (1 + 1j) / (1 - measured_w)
    after = layer((label,), 0) @ x
    return x, recovered.imag, ratio(x[2], x[0]), after


def pair(x, y):
    return np.array([x[i] * y[j] for i, j in PAIRS])


def probe(labels, d, eps):
    contact = (1 + 1j * eps) / (1 - 1j * eps)
    t, u = (1 + d) / 2, (1 - d) / 2
    x, a, z, X = single(labels[0], t)
    y, b, v, Y = single(labels[1], u)
    np.testing.assert_allclose(z * v, 1, atol=1e-13)
    delta = a - b
    live = layer(labels, 0, contact)
    # The swapped modes keep the tag labels in the same order.
    rev = single(labels[0], u)
    rev2 = single(labels[1], t)
    left, right = pair(x, y), pair(rev[0], rev2[0])
    free, other = pair(X, Y), pair(rev[3], rev2[3])

    def defect(launch, baseline):
        actual = live @ launch
        # (0,2) occupies two different cells, common phase reference.
        return (
            ratio(actual[0], actual[1]) - ratio(baseline[0], baseline[1])
        ) * baseline[1]

    s = -defect(left, free) / defect(right, other)
    g = 1j * delta * (s - 1) / (s + 1)
    np.testing.assert_allclose(live @ (left + s * right), free + s * other, atol=1e-13)
    initial = left / np.linalg.norm(left)
    terminal = layer(labels, 1, contact) @ live @ initial
    return dict(
        scale=float(abs(z - 1)),
        delta=delta,
        S=s,
        strength=g.real,
        near=float(abs(terminal[0]) ** 2),
        initial=initial,
    )


def rounded(x):
    return round(float(x), 10) + 0.0


def records(labels, eps):
    rows = []
    for d in D:
        m = probe(labels, d, eps)
        if d == D[0]:
            g0 = m["strength"]
        # Infer contact phase from the first scale, then predict all other scales.
        e = 2 * (1 - g0) / (2 * g0 + D[0] ** 2)
        pred = (2 - e * d * d) / (2 * (1 + e))
        np.testing.assert_allclose(pred, m["strength"], atol=1e-12)
        r = (1 + 1j * e) / (1 - 1j * e)
        # The held output 01 is fed by 01 and 02 at the preceding visit.
        w = m["initial"]
        p = (
            abs(
                A * r * w[0] + B * (A * A * w[1] + A * B * (w[2] + w[3]) + B * B * w[4])
            )
            ** 2
        )
        np.testing.assert_allclose(p, m["near"], atol=1e-13)
        rows.append(
            dict(
                delta=rounded(m["delta"]),
                scale=rounded(m["scale"]),
                reflection=[rounded(m["S"].real), rounded(m["S"].imag)],
                inferred=rounded(m["strength"]),
                phase_parameter=rounded(e),
                held_prediction=rounded(p),
                terminal_01=rounded(m["near"]),
            )
        )
    return rows


def report(mounted=False):
    info = source(mounted)[0]
    return dict(
        release=info["release"],
        manifest_sha256=info["manifest_sha256"],
        enrollment_sha256=info["enrollment_sha256"],
        sites=info["rim"][:4],
        neutral=records((4, 4), 0),
        charged=records((1, 5), 0),
        changed_phase=records((1, 5), 0.25),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    result = report(parser.parse_args().mounted)
    Path(__file__).with_name("result.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )
