"""Conserved duration response on one occupied catalogue tree, in matched counts."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import schur

from ..rest_reference.eligible import require
from . import second_volume as second
from . import tree_volume as v

OUT = Path(__file__).with_suffix(".json")
GROUP = 4077605815
BITS = 11
DRAWS = 4
PAD = 1.0e-5


def sweep(sector, gates):
    """Return one unprobed sweep and its mean response to the common dilation."""
    u = np.eye(len(sector.words), dtype=complex)
    d = np.zeros_like(u)
    for layer, gate in zip(sector.layers, gates, strict=True):
        d += u.conj().T @ sector._generator(layer) @ u
        u = gate @ u
    return u, d / len(gates)


def steady(u, d):
    """Pinch the duration response with no choices of logarithm branch."""
    t, w = schur(u, output="complex")
    phases = np.diag(t)
    dist = abs(phases[None, :] - phases[:, None])
    keep = dist < 1.0e-9
    p = w @ ((w.conj().T @ d @ w) * keep) @ w.conj().T
    return p, dist


def contrast(h, state):
    small = state.conj().T @ h @ state
    return small[1:, 1:] - small[0, 0].real * np.eye(3)


def meter(key, f):
    """Excess conserved duration matrix in strict-pair neutral-slot order."""
    _, sector, gates, _, state = second.apparatus(key, f)
    u, d = sweep(sector, gates)
    p, _ = steady(u, d)
    return contrast(p, state)


def finite(u, d):
    """Uniform independent draws from 0 to 2047, using binary averaging."""
    x = d
    for _ in range(DRAWS):
        step = u
        for _ in range(BITS):
            x = (x + step.conj().T @ x @ step) / 2
            step = step @ step
    return x


def response(key, f):
    _, sector, gates, _, state = second.apparatus(key, f)
    u, d = sweep(sector, gates)
    p, dist = steady(u, d)
    gap = np.min(dist + np.eye(len(dist)))
    require(gap > 0.0007, "distinct sweep phases for the named group")
    require(np.linalg.norm(p @ u - u @ p) < 1e-10, "conservation")
    x = finite(u, d)
    err = np.linalg.norm(x - p)
    require(2 * err < PAD, "delay comparison")
    return dict(
        D=contrast(d, state),
        next=contrast(u.conj().T @ d @ u, state),
        P=contrast(p, state),
        delayed=contrast(x, state),
        gap=gap,
        full_error=err,
        uniform_cost=float((state[:, 0] @ p @ state[:, 0]).real),
    )


def report():
    key, homes = v.find(GROUP)
    _, _, upper, edges, _ = v.panel([key], 0)
    data = {}

    def encode(m):
        return dict(
            real=np.round(m.real, 10).tolist(), imag=np.round(m.imag, 10).tolist()
        )

    for f in v.FIELDS:
        result = response(key, f)
        p = result["P"]
        phase = {}
        for sign, name in ((1, "plus_i"), (-1, "minus_i")):
            x = np.array([1, sign * 1j, 0]) / np.sqrt(2)
            phase[name] = round(float((x.conj() @ p @ x).real), 10)
        data[str(f)] = dict(
            response={k: encode(result[k]) for k in ("D", "next", "P", "delayed")},
            intact_mean=round(result["uniform_cost"], 10),
            phase=phase,
            min_chord=round(float(result["gap"]), 10),
            full_frobenius_error=round(float(result["full_error"]), 10),
        )
    return dict(
        group=GROUP,
        manifest_sha256=v.o.ci.g.PIN,
        orders_sha256=v.o.PIN,
        homes=homes.tolist(),
        neutral_homes=homes[upper[0]].tolist(),
        visits=edges[0].tolist(),
        units="radians per matched count",
        draws=DRAWS,
        maximum_sweeps_wait=DRAWS * (2**BITS - 1),
        excess_tolerance=PAD,
        fields=data,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
