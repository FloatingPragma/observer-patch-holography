"""Finite-outcome projected gates on the complete level zero sphere. See FINITE.md."""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.special import ndtr

from ..chime import memory, sphere, ticks
from . import meters

ROOT = Path(__file__).parent
D = 2
N = 12
H = memory.H
BOUNDS = np.r_[-np.inf, np.linspace(-8, 8, 33), np.inf]
READOUT = np.arange(-8.25, 8.5, 0.5)
SEED = 20261219
TRIALS = 128


def _basis(x):
    # Fock wave functions divided by the Gaussian of the zero level.
    return np.stack([np.ones_like(x), np.sqrt(2) * x], axis=-1)


def _spectral(kind, order):
    """Quadrature of the ideal spectral measure between kept levels."""
    v, w = hermgauss(order)
    if kind == "edge":
        z, zw = hermgauss(5)
        left = _basis((z + v[:, None]) / np.sqrt(2))
        right = _basis((z - v[:, None]) / np.sqrt(2))
        wave = (left[..., :, None] * right[..., None, :]).reshape(order, len(z), D * D)
        op = np.einsum("tzi,tzj,z->tij", wave, wave, zw) * (w / np.pi)[:, None, None]
        values = v * np.sqrt(2 / (5 / 6))
    else:
        wave = _basis(v)
        if kind == "p":
            wave = wave * ((-1j) ** np.arange(D))
        op = (
            wave[:, :, None].conj()
            * wave[:, None, :]
            * (w / np.sqrt(np.pi))[:, None, None]
        )
        values = v
    np.testing.assert_allclose(op.sum(axis=0), np.eye(op.shape[1]), atol=1e-12)
    return values, op


def _terminal():
    """Closed integral of the sharp x effects for levels zero and one."""
    b = BOUNDS
    c = ndtr(np.sqrt(2) * b)
    e = np.exp(-b * b) / np.sqrt(np.pi)
    d = c - np.where(np.isfinite(b), b, 0.0) * e
    a = -e / np.sqrt(2)
    return np.diff(np.array([[c, a], [a, d]]), axis=2).transpose(2, 0, 1)


def _blocks(kind, strength, phase, displacement, order):
    """Return positive Choi blocks for retained outputs, effects for the reset."""
    v, op = _spectral(kind, order)
    centre = (v[:, None] + v) / 2
    diff = v[:, None] - v
    kernel = np.exp(
        -strength * diff**2 / 4 + 1j * diff * (displacement - phase * centre)
    )
    if strength:
        cdf = ndtr((BOUNDS[:, None, None] - centre) * np.sqrt(2 * strength))
        sym = kernel * np.diff(cdf, axis=0)
    else:
        sym = kernel[None]
    # Choi row = (output, input). This formula keeps arbitrary input coherences.
    full = np.einsum("tii->ti", sym)
    total = np.einsum("bt,tij->bij", full, op)
    size = op.shape[1]
    flat = op.reshape(order, -1)
    kept = flat.T @ (sym @ flat.conj())
    trace = np.einsum("baiaj->bji", kept.reshape(-1, size, size, size, size))
    return kept, total - trace


@dataclass
class Gate:
    operators: np.ndarray
    labels: np.ndarray
    flags: np.ndarray
    effects: np.ndarray
    error: float

    def apply(self, psi, sites, draw):
        axes = tuple(sites) + tuple(i for i in range(N) if i not in sites)
        inv = np.argsort(axes)
        flat = psi.transpose(axes).reshape(2 ** len(sites), -1)
        rho = flat @ flat.conj().T
        probs = np.einsum("kij,ji->k", self.effects, rho).real
        weights = np.cumsum(np.maximum(probs, 0))
        index = np.searchsorted(weights, draw * weights[-1], side="right")
        out = self.operators[index] @ flat / np.sqrt(probs[index])
        updated = out.reshape(psi.shape).transpose(inv)
        return updated, int(self.labels[index]), int(self.flags[index])


def _decompose(kept, lost, error, terminal=False):
    n = lost.shape[-1]
    choices = []
    # Each eigenvector of a branch gives a hidden Kraus index. Only its bin and
    # overflow flag are reported. Terminal output is discarded, never flagged.
    for branch, blocks in enumerate((kept, lost)):
        for label, block in enumerate(blocks):
            vals, vecs = np.linalg.eigh(block)
            if vals.min() < -1e-11:
                raise ArithmeticError("negative branch")
            for val, vec in zip(vals, vecs.T):
                if val <= 1e-15:
                    continue
                if branch:
                    K = np.zeros((n, n), dtype=complex)
                    K[0] = vec.conj()
                else:
                    K = vec.reshape(n, n)
                choices.append((K * np.sqrt(val), label, branch if not terminal else 0))
    ops, labels, flags = map(np.asarray, zip(*choices))
    effects = ops.conj().transpose(0, 2, 1) @ ops
    defect = np.max(np.abs(effects.sum(axis=0) - np.eye(n)))
    if defect > 1e-11 or error > 1e-10:
        raise ArithmeticError("gate checks failed")
    return Gate(ops, labels, flags, effects, float(max(error, defect)))


def _compile(spec):
    low = _blocks(*spec, 36)
    high = _blocks(*spec, 60)
    delta = max(float(np.max(abs(a - b))) for a, b in zip(low, high))
    return _decompose(*high, delta)


def _circuit(log, reverse=False):
    edges, area, _, _ = memory.chart(log)
    assert len(area) == N and np.all(area == 5 / 6) and len(edges) == 30
    cache = {}
    plan = []

    def add(index, sites, *spec):
        if spec not in cache:
            cache[spec] = (
                _compile(spec) if spec else _decompose([], _terminal(), 0.0, True)
            )
        plan.append((index, tuple(sites), cache[spec]))

    for i, shift in enumerate(memory.impulse(log)):
        add(("load", i), [i], "x", 0.0, 0.0, float(shift))

    def advance(r, s):
        for half in range(2):
            order = range(len(edges) - 1, -1, -1) if reverse else range(len(edges))
            for j in order:
                add(("edge", r, half, j), edges[j], "edge", s / 2, H / 2, 0.0)
            if half == 0:
                for i in range(N):
                    add(("rate", r, i), [i], "p", s, H, 0.0)

    for r in range(4):
        advance(r, H)
    for i in range(N):
        add(("early", i), [i], "x", 1.0, 0.0, 0.0)
    signs = [_compile(("x", 0.0, 0.0, direction)) for direction in (-1.0, 1.0)]
    for i in range(N):
        plan.append((("kick", i), (i,), signs))
    advance(4, 0.0)
    for i in range(N):
        add(("late", i), [i])
    return plan, max(g.error for g in [*cache.values(), *signs])


def _one(plan, rng):
    # This sampling of diagonal thermal inputs also supplies the pre-shift total.
    source = tuple((rng.random(N) < 1 / 3).astype(int))
    psi = np.zeros((D,) * N, dtype=complex)
    psi[source] = 1
    signs = rng.choice([-1, 1], N)
    labels = np.zeros(len(plan), dtype=np.uint8)
    flags = np.zeros_like(labels)
    for j, ((name, *coords), sites, gate) in enumerate(plan):
        if name == "kick":
            gate = gate[int(signs[sites[0]] > 0)]
        psi, labels[j], flags[j] = gate.apply(psi, sites, rng.random())
    return int(sum(source)), signs, labels, flags


def _payload():
    log = json.loads((ROOT / "records/0/home.json").read_text())
    sphere.verify(log)
    return log


def acquire():
    log = _payload()
    rng = np.random.default_rng(SEED)
    plan, defect = _circuit(log)
    total, signs, bins, flags = map(
        np.array, zip(*(_one(plan, rng) for _ in range(TRIALS)))
    )
    clock = ticks.Receipts(log)
    for _ in range(4):
        clock.close()
    clock.first()
    clock.close()
    folder = ROOT / "finite_data"
    folder.mkdir(exist_ok=True)
    np.savez_compressed(
        folder / "primary.npz",
        J=total,
        kick=signs,
        bins=bins,
        flags=flags,
        source=log["records_sha256"],
        seed=SEED,
        gate_defect=defect,
        valid=np.ones(TRIALS, dtype=np.uint8),
        **clock.packet(),
    )


def _stats(x):
    x = np.asarray(x, dtype=float)
    return dict(mean=float(x.mean()), se=float(x.std(ddof=1) / np.sqrt(len(x))))


def _observables(log, tape, basis):
    k, V, _ = basis
    # First multiplet, anchored at corner 0 to remove eigensolver conventions.
    band = np.isclose(k, k[0])
    weights = V[0, band] / np.linalg.norm(V[0, band])
    modes = V[:, band]
    y, z, j = tape["early"], tape["late"], tape["kick"]
    response = (j - j.mean()) @ z / (N - 1)
    m = meters.read(log, tape, basis)["means"][1:][band]
    a = 1 - H * H * k[0] / 2
    angle = (((y + z - H * j) @ modes) - (1 + a) * m[:, 0] - H * m[:, 1]) @ weights
    return float(response), float(np.cos(angle))


def _summary(rows):
    return dict(
        response=_stats([row[0] for row in rows]),
        cosine=_stats([row[1] for row in rows]),
    )


def _decode(bins, signs):
    data = READOUT[bins]
    prep = data[12:300].reshape(4, 72)
    return dict(
        edge=np.stack([prep[:, :30], prep[:, 42:]], axis=1),
        rate=prep[:, 30:42],
        early=data[300:312],
        kick=signs,
        late=data[-12:],
        lag=1,
    )


def _binned_prediction(log, basis):
    """Independent unconditional Gaussian calculation before binning."""
    gram = basis[2].T @ basis[2]
    ident, Z = np.eye(N), np.zeros((N, N))
    mean = np.r_[np.zeros(N), memory.impulse(log)]
    cov = 1.5 * np.eye(2 * N)
    half = np.block([[ident, Z], [-H * gram / 2, ident]])
    drift = np.block([[ident, H * ident], [Z, ident]])
    for turn in range(5):
        s = H if turn < 4 else 0.0
        if turn == 4:
            cov[N:, N:] += ident / 2  # first detector recoil
        for S in [half, drift, half]:
            mean = S @ mean
            cov = S @ cov @ S.T
            if S is drift:
                cov[:N, :N] += ident * s / 2
            else:
                cov[N:, N:] += gram * s / 4
    stdev = np.sqrt(cov.diagonal()[:N])

    def above(sign):
        return ndtr((mean[:N] + H * sign - BOUNDS[1:-1, None]) / stdev)

    return float(0.25 * (above(1) - above(-1)).sum(axis=0).mean())


def audit():
    """Read archived finite pointers only. Generate independent ideal controls."""
    log = _payload()
    path = ROOT / "finite_data/primary.npz"
    basis = meters.conditioning.modes(log)
    with np.load(path, allow_pickle=False) as arc:
        if (
            arc["source"].item() != log["records_sha256"]
            or not arc["valid"].all()
            or arc["bins"].shape != (TRIALS, 408)
            or arc["flags"].shape != arc["bins"].shape
            or not np.all(np.abs(arc["kick"]) == 1)
        ):
            raise ValueError("record identity, dimensions or preparation mismatch")
        clock = ticks.verify(arc, 4, 1, 20)
        rows = [
            _observables(log, _decode(b, j), basis)
            for b, j in zip(arc["bins"], arc["kick"], strict=True)
        ]
        labels = arc["bins"][:, np.r_[12:312, 396:408]]
        flags = arc["flags"].sum(axis=1)
        source = dict(
            seed=int(arc["seed"]),
            header_j=_stats(arc["J"]),
            flags=_stats(flags),
            flagged_trials=int((flags > 0).sum()),
            pointer_tails=int(np.isin(labels, [0, len(READOUT) - 1]).sum()),
            max_gate_defect=float(arc["gate_defect"]),
        )
    exact, grouped, silent = [], [], []
    for i in range(TRIALS):
        for mute in (False, True):
            tape, _ = meters.acquire(log, 200000 + i, mute=mute)
            if not mute:
                exact.append(_observables(log, tape, basis))
            for name in ("edge", "rate", "early", "late"):
                tape[name] = READOUT[np.searchsorted(BOUNDS, tape[name]) - 1]
            (silent if mute else grouped).append(_observables(log, tape, basis))
    k = basis[0][0]
    a = np.array([2 - H * H * k / 2, H])
    variance = a @ meters.analytic(np.array([k]), 0)[0] @ a + (1 + H**2) / 2
    return dict(
        level=0,
        trials=TRIALS,
        clock=clock,
        input=source,
        sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        finite=_summary(rows),
        ideal=_summary(exact),
        binned_ideal=_summary(grouped),
        frozen_binned=_summary(silent),
        ideal_prediction=dict(
            response=H,
            cosine=float(np.exp(-variance / 2)),
            binned_response=_binned_prediction(log, basis),
        ),
    )


if __name__ == "__main__":
    print(json.dumps(audit(), allow_nan=False, indent=2))
