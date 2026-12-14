"""Paired spin occupations on 64 patches, plus two separately read stores."""

from itertools import product
from math import pi

import numpy as np

from ..charged_ring import frames, spin
from .contacts import REST, SIDE, SITES, axes, port, rates, shift
from .read import motion


def band(q, delta, gain):
    """Programme an inlet and tip rotation from the moving settings."""
    phase = np.asarray(q)
    move = np.einsum("i,ijk->jk", np.sin(phase), axes())
    off = -gain*((3-np.cos(phase).sum())*np.eye(2)-1j*move)
    return np.block([[delta*np.eye(2), off], [off.conj().T, -delta*np.eye(2)]])


def settings(s):
    fit = motion(rates(s))
    if fit["offset"][0] == 0:
        raise ValueError("An occupied preparation requires a resolved line")
    return tuple(sum(fit[key])/2 for key in ("offset", "speed"))


def sea(s):
    d, g = settings(s)
    if not np.all(s.prices[:SITES] > s.prices[SITES:2*SITES]):
        raise ValueError("This preparation requires the tips to cost more")
    columns = []
    for q in product(2*pi*np.arange(SIDE)/SIDE, repeat=3):
        _, directions = np.linalg.eigh(band(q, d, g))
        columns.append(port(q, s.dim == 10) @ directions[:, :2])
    return np.column_stack(columns)


def banks(s, store=0):
    """For either store remove one input from it, or add one to the other store."""
    if store not in (0, 1):
        raise ValueError("Choose one of two stores")
    filled = sea(s)
    tip, _, inlet, spare = port(REST, s.dim == 10).T
    # At zero the two negative eigenvectors span the inlet exactly.
    filled[:, :2] = np.column_stack([inlet, spare])
    return {"ref": (filled, [1, 1]),
            "extra": (np.column_stack([filled, tip]), [store, 1-store]),
            "hole": (filled[:, 1:], [1+store, 2-store])}


def weigh(s, store=0):
    records = {}
    code = frames.code()[0][:, 0] if s.dim == 10 else np.eye(2)[:, 0]
    internal = np.vdot(code, spin.energy() @ code).real if s.dim == 10 else 0.
    for name, (v, parked) in banks(s, store).items():
        prices = s.work(v)
        prices[0] += s.prices[-2:] @ parked
        prices[-1] += internal*sum(parked)
        hv = s.h @ v
        leak = np.linalg.norm(hv - v @ (v.conj().T @ hv))
        records[name] = dict(work=prices.tolist(), width=float(leak),
                             load=v.shape[1], stores=parked)
    raw = np.array([records[k]["work"] for k in ("extra", "hole")])-records["ref"]["work"]
    # Independent sharp transfers to the two positions of the first patch.
    base = []
    for i in (0, SITES):
        w = np.zeros((2*SITES, s.dim), complex)
        w[i] = code
        base.append(s.work(w.reshape(-1, 1)))
    transfer = np.mean(base, axis=0)
    transfer[-1] -= internal
    zero = np.stack([transfer, -transfer])
    zero[:, 0] += [-s.prices[store-2], s.prices[-1-store]]
    return dict(records=records, raw=raw.sum(axis=1).tolist(), zero=zero.sum(axis=1).tolist(),
                relative=(raw-zero).sum(axis=1).tolist())


def chart(s):
    """Only the patches turn. A filled direction pair contributes determinant one."""
    if s.dim != 10:
        raise ValueError("Use the full route code")
    inputs = banks(s)
    a, b = spin.half_turns()[:2]
    u = a[0] @ b[1]
    opposite = b[1] @ a[0]
    results = {}
    for name, (v, _) in inputs.items():
        turned = np.einsum("ab,xbi->xai", u.conj().T @ opposite,
                           v.reshape(-1, 10, v.shape[1])).reshape(v.shape)
        results[name] = float(spin.overlap(v, turned).real)
    return results


def exchange(s, axis=0):
    """Translate two upper packets by half a period on the occupied guide."""
    d, g = settings(s)
    full = s.dim == 10
    packets = np.zeros((s.h.shape[0], 2), complex)
    for q in product(2*pi*np.arange(SIDE)/SIDE, repeat=3):
        _, basis = np.linalg.eigh(band(q, d, g))
        # Project the two tip inputs into the upper pair at each pitch.
        upper = basis[:, 2:] @ basis[:2, 2:].conj().T
        upper /= np.linalg.norm(upper, axis=0)
        packets += port(q, full) @ upper / np.sqrt(SITES)

    def translate(v):
        move = shift(axis)**(SIDE//2)
        return np.stack([move @ a for a in v.reshape(2, SITES, -1)]).reshape(v.shape)

    common = sea(s)
    second = translate(packets)
    out = {}
    for key, j in (("aligned", 0), ("opposite", 1)):
        v = np.column_stack([common, packets[:, 0], second[:, j]])
        if np.linalg.norm(v.conj().T @ v-np.eye(v.shape[1])) > 1e-10:
            raise ValueError("Packets do not occupy separate ports")
        out[key] = float(spin.overlap(v, translate(v)).real)
    return out
