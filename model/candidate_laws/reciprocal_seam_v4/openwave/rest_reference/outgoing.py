"""Read the pair phase across actual consecutive stops of a three-marker release."""

import json
from hashlib import sha256
from pathlib import Path
import os
import numpy as np

from . import passage as p


def rotate(columns, n, starts=(0, 1)):
    # Ordered columns are in the colex numbering x + C(y,2).
    v = columns.copy()
    x, y = p.coordinates(2)
    for start in starts:
        if n == 1:
            j = np.arange(start, p.N - 1, 2)
            mix = (0.5 + 0.5j) * (v[j] - v[j + 1])
            v[j] -= mix
            v[j + 1] += mix
            continue
        for u in (x, y):
            lower = (u % 2 == start) & (u < p.N - 1)
            if u is x:
                lower &= x + 1 < y
            j = np.where(lower)[0]
            k = j + (1 if u is x else y[j])
            z = (0.5 + 0.5j) * (v[j] - v[k])
            v[j] -= z
            v[k] += z
    return v


def report(w, ref):
    u = np.vdot(w, ref)
    return dict(
        overlap=[float(u.real), float(u.imag)],
        angle=float(-np.angle(u)),
        modulus=float(abs(u)),
    )


def isolation(window, ldc):
    # Keep the right address in a separate orthogonal register after a gap
    # pass. Unitary changes of that register leave all target rates invariant.
    x, y = p.coordinates(2)
    close = y - x <= 4
    mu = float(np.linalg.norm(window) ** 2)
    yes = float(np.linalg.norm(window[close]) ** 2)
    aft = rotate(window, 2)
    jump = float(abs(np.vdot(window, aft)))
    chord = np.sqrt(max(0.0, 2 * (mu - jump)))

    def lower(k):
        return max(0.0, float(mu - (np.sqrt(mu - yes) + k * chord) ** 2))

    # Numerical compression only. Omitted modes can change a probability by
    # at most their total weight, and cannot lower the retained contribution.
    _, basis = np.linalg.eigh(window.conj().T @ window)
    top = window @ basis[:, -8:]
    kept = float(np.linalg.norm(top) ** 2)
    tail = max(0.0, mu - kept)
    reply = 0.0
    for w in top.T:
        weight = float(np.linalg.norm(w) ** 2)
        if weight < 1e-14:
            tail += weight
            continue
        z = p.flight(p.unit(w), 2, 40, ldc)
        reply += weight * float(np.linalg.norm(z[close]) ** 2)
    assert reply + tail + 1e-10 >= lower(40)
    return dict(
        accepted=mu,
        initial=yes,
        return_modulus=jump,
        chord=float(chord),
        bound20=p.reported_lower(lower(20)),
        bound40=p.reported_lower(lower(40)),
        direct40=reply,
        omitted=tail,
    )


def release(split, d, steps, ldc):
    pin, tin, pout, tout, _, _ = p.join(2)
    _, probe, _ = p.spin(1, 0.5 + d, p.PROBE)
    target = p.separated() if split else p.spin(2, 0.5, p.TARGET)[1].sum(1)
    a = p.unit(probe.sum(1)[pin] * target[tin])
    v = p.flight(a, 3, steps, ldc)
    return v, target


def read_one(split, d, steps, ldc):
    v, target = release(split, d, steps, ldc)
    _, _, pout, tout, _, _ = p.join(2)
    y = p.flight(v, 3, 1, ldc)
    x1, x2 = p.coordinates(2)
    n = len(x1)
    m = np.zeros((n, p.N), complex)
    m[tout, pout] = v
    suffix = rotate(m, 2)
    raw = []
    # Terminal tomography on separate, undisturbed stops, with the same
    # signed uniform control in the three-marker sector.
    for state in (v, y):
        u = 1 / np.sqrt(len(state))
        weights = []
        recover = np.zeros_like(state)
        for z in p.PHASES:
            intensity = abs(u + z * state) ** 2
            weights.append(float(intensity.sum()))
            recover += np.conj(z) * intensity / (4 * u)
        np.testing.assert_allclose(state, recover, atol=2e-14, rtol=0)
        raw.append(weights)
    panels = []
    for gap in (0, 10, 18):
        flag = np.arange(p.N)[None, :] - x2[:, None] >= gap
        window = m * flag
        if gap == 10:
            continuation = isolation(window, ldc)
        forward = rotate(window.T, 1).T
        met = report(forward[tout, pout], y)
        local = report(window, suffix)
        if gap >= 10:
            np.testing.assert_allclose(
                met["overlap"], local["overlap"], atol=2e-12, rtol=0
            )
        panels.append(
            dict(
                minimum_gap=gap,
                probability=float(np.vdot(window, window).real),
                compared=met,
                projected=local,
                marked=report(window, rotate(window, 2)),
            )
        )
    return dict(
        d=d,
        split=split,
        sweep=steps,
        weights=raw,
        continuation=continuation,
        total=report(v, y),
        input=report(target, p.flight(target, 2, 1, ldc)),
        panels=panels,
    )


def read(mounted=False, ldc=None):
    raw = Path(p.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(raw)
    assert p.step.wire(mounted)["manifest_sha256"] == prior["manifest_sha256"]
    checks = []
    for r in prior["trials"]:
        if r["d"] in (0.58, 0.86):
            c = read_one(r["split"], r["d"], r["sweeps"], ldc)
            assert c["panels"][1]["probability"] >= r["close"][-1] - 1e-12
            checks.append(c)
    return dict(
        manifest=prior["manifest_sha256"],
        passage_sha256=sha256(raw).hexdigest(),
        results=checks,
    )


if __name__ == "__main__":
    p.cli(lambda mounted: read(mounted, os.getenv("LDC_ROOT")), __file__)
