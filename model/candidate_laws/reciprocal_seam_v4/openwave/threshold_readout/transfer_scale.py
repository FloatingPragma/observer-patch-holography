"""Cell-pitch transfer and label interference on a finite charged flight."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...research.free_records.box import cli
from . import charge_detuning as c

BINS = [[15, 18], [22, 25]]
START = 80
N = c.m.p.N


def modes(cells):
    """Unitary finite Fourier analyser with two alternating-guide rays per pitch."""
    x = np.arange(2 * cells)
    k = np.rint(np.fft.fftfreq(cells) * cells).astype(int)
    cot = 1 / np.tan(np.pi * k[1:] / cells)
    root = np.sqrt(cot**2 + 2)
    r = np.r_[0, (cot + root) / 2, np.inf, (cot - root) / 2]
    k = np.tile(k, 2)
    h = 0.5 + 1j * (0.5 + np.where(np.isfinite(r), r, 0))
    w = np.ones(2 * cells, complex)
    np.divide(h - 1 - 1j, h, out=w, where=np.isfinite(r))
    t = np.exp(-2j * np.pi * k[:, None] * (x // 2) / cells)
    t *= np.where(x % 2, np.conjugate(w[:, None]), 1) / np.sqrt(
        cells * (1 + np.abs(w[:, None]) ** 2)
    )
    return k, r, t


KL, L, TL = modes(100)
KR, R, TR = modes(60)
LEFT = (abs(KL) <= 12) & (abs(L) < 0.5)


def packet(meter):
    q = c.m.prepare(c.SETTINGS[0], 46)[1]
    assert not np.any(q[:START])
    if meter:
        selected = TR[abs(KR) <= 1]
        q[START:] = selected.conj().T @ (selected @ q[START:])
    return q


def flight(d, u, layers, meter, full=False, sweeps=c.m.STOP):
    prefix = c.m.p.step.schedule(layers, N - 1)[2]
    p = c.m.prepare(d, 46)[0]
    q = packet(meter)
    v = np.outer(p, q)
    for g in prefix[::-1]:
        c.m.layer(v, g, True)
    assert np.linalg.norm(np.tril(v)) < 1e-12
    for _ in range(sweeps):
        for g in layers:
            if full:
                assert u == 0
                i = np.array(g)
                a, b = v[i, i + 1], v[i + 1, i]
                c.m.layer(v, g)
                v[i, i + 1], v[i + 1, i] = b, a
            else:
                c.visit(v, g, 8 * c.CHI * u)
    for g in prefix:
        c.m.layer(v, g)
    assert abs(np.linalg.norm(q) - np.linalg.norm(v)) < 1e-12
    return v


def separate(d, u, layers, meter):
    """Same lower and probe profiles on independent matched guides."""

    def one(profile, f):
        z = profile[:, None].copy()
        prefix = c.m.p.step.schedule(layers, N - 1)[2]
        for g in prefix[::-1]:
            z = c.m.p.step.visit(z, g, 0, -np.pi / 4)
        for _ in range(c.m.STOP):
            for g in layers:
                z = c.m.p.step.visit(z, g, f, np.pi / 4)
        for g in prefix:
            z = c.m.p.step.visit(z, g, 0, np.pi / 4)
        return z[:, 0]

    v = np.outer(one(c.m.prepare(d, 46)[0], 0), one(packet(meter), 8 * c.CHI * u))
    a, b = rank(v)
    return [[norm(z[select(d, lo, hi)]) for z in (a, b)] for lo, hi in BINS]


def rank(v):
    return tuple(TL @ np.triu(z, 1)[:, START:] @ TR.T for z in (v, v.T))


def select(d, lo, hi):
    sign = -1 if d == c.SETTINGS[0] else 1
    right = (sign * KR >= lo) & (sign * KR <= hi) & (R > 0)
    return np.where(LEFT[:, None] & right[None, :])


def norm(v):
    return float(np.linalg.norm(v) ** 2)


def readout(v, d):
    a, b = rank(v)
    out = []
    for lo, hi in BINS:
        i, j = select(d, lo, hi)
        r, t = R[j], L[i]
        delta = r - t
        assert np.min(delta) > 0 and np.max(delta) < 2
        x, y = a[i, j], b[i, j]
        w = (r * r + t * t) / (2 * r * t - 1)
        out.append(
            dict(
                right=norm(x),
                left=norm(y),
                weighted=norm(delta * x / 2),
                unit=norm((y - 1j * delta * x) / np.sqrt(5)),
                parallel=norm((y - delta * x) / np.sqrt(5)),
                full=norm((w * y - 1j * delta * x) / np.sqrt(w * w + delta**2)),
            )
        )
    return out


def decode(right, left, weighted, unit, parallel, full, xp=np):
    y = 4 * weighted
    x = (y + left - 5 * unit) / 2
    z = (y + left - 5 * parallel) / 2
    return xp.sqrt(y / left), x / left, z, y - (x * x + z * z) / left


def read(mounted=False):
    chart = c.m.p.step.wire(mounted)
    source = Path(c.__file__).with_suffix(".json").read_bytes()
    ref = json.loads(source)
    assert chart["manifest_sha256"] == ref["manifest_sha256"]
    assert (
        sha256(Path(c.m.__file__).with_suffix(".json").read_bytes()).hexdigest()
        == ref["connected_sha256"]
    )
    layers = chart["layers"]
    runs = []
    for meter in (False, True):
        for d in c.SETTINGS:
            for u, full in [(0, False), (1, False), (-1, False), (0, True)]:
                v = flight(d, u, layers, meter, full)
                if not meter and not full:
                    key = {0: "balanced", 1: "positive", -1: "negative"}[u]
                    assert (
                        abs(
                            norm(np.tril(v, -1))
                            - ref["tests"][str(d)][key]["lower_left"]
                        )
                        < 1e-12
                    )
                runs.append(
                    dict(
                        incoming_meter=meter,
                        d=d,
                        u=u,
                        full_swap=full,
                        ports=readout(v, d),
                        separate=None if full else separate(d, u, layers, meter),
                    )
                )
    return dict(
        release=chart["release"],
        manifest_sha256=chart["manifest_sha256"],
        source_sha256=sha256(source).hexdigest(),
        passed=norm(packet(True)),
        bins=BINS,
        runs=runs,
        held_counts=400,
        held=[
            dict(d=d, u=u, ports=readout(flight(d, u, layers, True, sweeps=80), d))
            for d in c.SETTINGS
            for u in (0, 1)
        ],
    )


if __name__ == "__main__":
    cli(read, __file__)
