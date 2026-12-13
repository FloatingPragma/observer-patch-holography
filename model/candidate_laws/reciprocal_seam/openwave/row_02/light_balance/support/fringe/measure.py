"""Infer two kinds of work from the rates of reversing a single ordinary opening."""

import argparse
import cmath
from hashlib import sha256
import json
from math import acos, log, sin
from pathlib import Path

from mpmath import mp
import numpy as np
from scipy.linalg import expm
import sympy as sp

from .. import phase
from ..branches import openings as b

HERE = Path(__file__).parent
OUT = HERE / "counts.json"
DT = 1 / 3
OTHER = 1553752999


def decode(rates):
    """Only two reversal rates at each of three delays. The third is a check."""
    z = [complex(2 * x - 1, 2 * y - 1) for x, y in rates]
    if not all(0 < abs(v) < 1 for v in z[:2]):
        raise ValueError("No usable loss of contrast")
    d1, d2 = (-log(abs(v)) for v in z[:2])
    r = d2 / d1 - 2
    if not -2 < r < 2:
        raise ValueError("No resolved rotation")
    theta = acos(r / 2)
    occupation = d1 / (1 - r / 2)
    phi, psi = map(cmath.phase, z[:2])
    slope = (psi - r * phi) / (2 - r)
    optical = occupation * sin(theta)
    predicted = [
        cmath.exp(1j * n * slope + occupation * (cmath.exp(-1j * n * theta) - 1))
        for n in (1, 2, 3)
    ]
    error = max(abs(x - y) for x, y in zip(z, predicted, strict=True))
    return {
        "twice_cos": round(r, 10),
        "third_predicted": rates_for(predicted[2]),
        "largest_complex_error": round(error, 11),
        "stationary": round(-slope / DT, 10) if error < 1e-8 else None,
        "radiation": round(optical / DT, 10) if error < 1e-8 else None,
    }


def rates_for(z):
    return [round((1 + v) / 2, 14) for v in (z.real, z.imag)]


def prepare(chart, receiver, swap):
    links, m = phase.incidence(chart["faces"])
    assert links == [(x, y) for x, y, _ in chart["links"]]
    e = sp.Matrix([sp.Rational(v) for _, _, v in chart["links"]])
    sites = sorted(set(sum(chart["faces"], [])))
    cut = sp.Matrix([[int(s == x) - int(s == y) for x, y in links] for s in sites])
    if swap:
        # Newly prepared stationary field with just the second L and U interchanged.
        q = cut * e
        j, k = sites.index(OTHER), sites.index(b.STORE)
        assert (q[j], q[k]) == (-3, 0)
        q[j], q[k] = 0, -3
        reduced = cut[1:, :]
        e = reduced.T * (reduced * reduced.T).inv() * q[1:, :]
        assert cut * e == q
    assert m.T * e == sp.zeros(m.cols, 1)
    kick = sp.zeros(len(links), 1)
    kick[links.index((b.A, receiver))] = 3
    return m, e, kick


def resolved_rates(m, initial, kick, local, levels):
    """Contract the same truncated oscillators with guard digits before rounding."""
    # The unshifted arm has only the ground state, so the cross term needs
    # one matrix element per mode. The common load phase cancels exactly.
    assert not any(m.T * initial)
    ctx = mp.clone()
    ctx.dps = 45
    gram = m.T * m
    eig, axes = ctx.eigsy(ctx.matrix(gram.tolist()))
    curl = m.T * kick
    field = initial + kick - m * gram.inv() * curl
    delta = (field.dot(field) - initial.dot(initial)) / 36

    def number(x):
        return ctx.mpf(int(x.p)) / int(x.q)

    price = number(delta) + ctx.mpf(str(local))
    turns = [ctx.acos(1 - k / 18) for k in eig]
    ladder = ctx.zeros(levels)
    for j in range(1, levels):
        ladder[j, j - 1], ladder[j - 1, j] = ctx.sqrt(j), -ctx.sqrt(j)
    factors = []
    for i, t in enumerate(turns):
        v = sum(axes[j, i] * number(x) for j, x in enumerate(curl))
        amp = v / ctx.sqrt(eig[i] * 108 * ctx.sin(t))
        col = ctx.expm(amp * ladder)[:, 0]
        factors.append([a * a for a in col])
    rows = []
    for n in (1, 2, 3):
        z = ctx.exp(-1j * n * price / 3)
        for t, weights in zip(turns, factors, strict=True):
            z *= sum(w * ctx.exp(-1j * n * t * j) for j, w in enumerate(weights))
        rows.append([int(ctx.nint((1 + x) * 10**14 / 2)) / 10**14 for x in (z.real, z.imag)])
    return rows


def simulate(m, initial, kick, terms, *, local=0, per_load=0, levels=16):
    """Propagate the oscillator arms, project back onto the full incoming column."""
    matrix = np.asarray(m, dtype=float)
    eig, axes = np.linalg.eigh(matrix.T @ matrix)
    turns = np.arccos(1 - eig / 18)
    freqs = np.sin(turns) / DT
    modes = matrix @ axes / np.sqrt(eig)
    a = np.diag(np.sqrt(np.arange(1, levels)), 1)
    rows = []
    for n in (1, 2, 3):
        paths = []
        for left, right, shift, coin, collar, twice in terms:
            assert collar == 2 and coin in (0, 1)
            assert (left, right) == ((4, 5) if shift else (5, 4))
            field = np.asarray(initial + kick * (shift // 3), dtype=float).ravel()
            projection = modes.T @ field
            gradient = field - modes @ projection
            cost = gradient @ gradient / 36 + (local if shift else 0)
            cost += per_load * (b.native.N[left] + b.native.N[right])
            state = np.array([cmath.exp(-1j * n * DT * cost)])
            for amp, turn in zip(projection / np.sqrt(36 * freqs), turns, strict=True):
                u = expm(amp * (a.T - a))
                rotated = np.exp(-1j * n * turn * np.arange(levels)) * u[:, 0]
                state = np.kron(state, u.T @ rotated)
            # Forward amplitude and its conjugate in the c1 blank projection.
            paths.append((shift, (twice / 2) ** 2 * state))
        entry = []
        for setting in (1, -1j):
            blank = sum(v * (setting if d else 1) for d, v in paths)
            entry.append(round(float(np.vdot(blank, blank).real), 14))
        rows.append(entry)
    resolved = resolved_rates(m, initial, kick, local, levels)
    assert np.allclose(rows, resolved, rtol=0, atol=2e-14)
    return resolved


def run():
    raw = b.support.OUT.read_bytes()
    receipt = json.loads(raw)
    source = json.loads(b.OUT.read_text())
    assert source == b.run() and source["receipts_sha256"] == sha256(raw).hexdigest()
    result = {
        k: source[k]
        for k in ("release", "run", "lead", "manifest_sha256", "receipts_sha256")
    }
    terms = source["arms"][0]["signed_terms"]
    assert source["arms"][1]["signed_terms"] == terms
    cases = {}
    for name, x, chart, flip, bias in [
        ("H", b.H, 0, False, 0),
        ("B", b.B, 0, False, 0),
        ("other_lower_moved", b.H, 0, True, 0),
        ("added_loop", b.H, 3, False, 0),
        ("local_extra", b.H, 0, False, 1 / 20),
        ("common_load_extra", b.H, 0, False, 0),
    ]:
        m, e, w = prepare(receipt["charts"][chart], x, flip)
        rates = simulate(
            m,
            e,
            w,
            terms,
            local=bias,
            per_load=11 if name == "common_load_extra" else 0,
        )
        cases[name] = dict(receiver=x, rates=rates, **decode(rates))
    return dict(
        **result,
        scope="Simulated reversal probabilities, three waits. No photon gate.",
        source=b.A,
        cases=cases,
        rest_energy=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    s = json.dumps(run(), indent=2) + "\n"
    if args.verify:
        assert s == OUT.read_text()
    else:
        OUT.write_text(s)
