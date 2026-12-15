"""Infer finite-guide stationary work from blank returns and inserted signs."""

from dataclasses import dataclass
import json

import numpy as np
from scipy.linalg import expm

from . import fringes as fr, source as s

WINDOW = 64
EPS = 1e-9


def signs(n, cuts):
    odd = np.diag([(-1.)**i for i in range(n)])
    swap = []
    for visit in (0, 1):
        p = np.arange(n)
        for k in range(visit, n-1, 2):
            p[k], p[k+1] = p[k+1], p[k]
        swap.append(np.eye(n)[p])
    controls = dict(field_a=(0, odd), field_b=(1, odd),
                    swap_a=(0, swap[0]), swap_b=(1, swap[1]))
    if cuts:
        for i in range(1, n):
            op = np.diag(np.where(np.arange(n) >= i, -1., 1.))
            controls[f"cut{i}_a"] = (0, op)
            controls[f"cut{i}_b"] = (1, op)
    for k in (0, n//2, n-1):
        controls[f"hit_{k}"] = (0, np.diag(1-2*(np.arange(n) == k)))
    return controls


def signals(f, side, q):
    """Amplitude components of the routed root with the other arm at rest."""
    n = len(s.ARM[side])
    a, b = [expm(-1j*s.transport(f, q, side, visit)) for visit in (0, 1)]
    u = b @ a
    powers = [np.eye(n)]
    for _ in range(2*WINDOW+5):
        powers.append(u @ powers[-1])
    rows = np.array(powers)
    left = rows[:WINDOW, 0, :]
    right = rows[:WINDOW, :, 0].T
    out = dict(ordinary=rows[:, 0, 0])
    for key, (visit, op) in signs(n, f is None).items():
        inserted = u @ op if visit == 0 else b @ op @ a
        out[key] = left @ inserted @ right
    return out


def records(f, side):
    """Read the eight unconditional blank probabilities for each comparison.

    Only the three distinct charge values need separate propagation. The
    analyzer selects the lower. Failed returns never enter the numerator.
    """
    trays = [signals(f, side, q) for q in (1, 0, -3)]
    result = {}
    weights = abs(s.gate()[:, 0])**2
    for key in trays[0]:
        rest = (sum(weights[1:4])*trays[0][key]+weights[4]*trays[1][key])
        selected = weights[5]*trays[2][key]
        rates = np.array([[abs(weights[0]*t+rest+sign*selected)**2 for t in fr.TURNS]
                          for sign in (1, -1)])
        result[key] = fr.contrast(rates)/.4
    return result


@dataclass
class Filter:
    nodes: np.ndarray
    polynomials: np.ndarray
    radius: np.ndarray
    leakage: np.ndarray
    eps: float


def filters(moments, size, eps=EPS):
    """Use only the first WINDOW+1 ordinary readings and a dimension cap."""
    idx = np.arange(WINDOW)
    def toeplitz(offset):
        times = idx[None, :]-idx[:, None]+offset
        p = moments[abs(times)]
        return np.where(times < 0, p.conj(), p)

    # Real and imaginary channel errors are each at most 4 eps / .4.
    error = 15*eps+1e-12
    gram, step = toeplitz(0), toeplitz(1)
    gram = (gram+gram.conj().T)/2
    values, v = np.linalg.eigh(gram)
    floor = values[-size]-WINDOW*error
    if floor <= 0:
        raise ValueError("Unresolved span")
    basis = v[:, -size:]/np.sqrt(values[-size:])
    nodes = np.linalg.eigvals(basis.conj().T @ step @ basis)
    nodes /= abs(nodes)
    # Minimum coefficient norm filters for all candidate multipliers.
    coefficients = np.linalg.pinv(nodes[:, None]**idx)
    l1 = abs(coefficients).sum(axis=0)
    weights = np.diag(coefficients.conj().T @ gram @ coefficients).real-error*l1**2
    if min(weights) <= 0:
        raise ValueError("Unresolved root weight")
    defect = np.linalg.norm(step @ coefficients-(gram @ coefficients)*nodes, axis=0)
    radius = (defect+2*error*np.sqrt(WINDOW)*l1)/np.sqrt(floor*weights)
    distances = abs(nodes[:, None]-nodes[None, :])+4*np.eye(size)
    separation = (distances-radius[None, :]).min(axis=1)
    if np.any(separation <= 2*radius):
        raise ValueError("Unresolved spectral disks")
    return Filter(nodes, coefficients, radius, radius/separation, error)


def diagonal(bank, taps, plain):
    """Two forward filters, with the extra sweep containing the chosen sign."""
    a = bank.polynomials
    gain = abs(a).sum(axis=0)**2
    top = np.diag(a.T @ taps @ a)
    bottom = np.diag(a.T @ plain @ a)
    if min(abs(bottom)-gain*bank.eps) <= 0:
        raise ValueError("Unresolved filtered return")
    answer = top/bottom
    leak = bank.leakage
    mixture = (2*leak+2*leak**2)/(1-2*leak**2)
    noise = (1+abs(answer))*gain*bank.eps/(abs(bottom)-gain*bank.eps)
    return answer.real, noise+mixture


def infer(data, size, tilt, eps=EPS):
    ordinary = data["ordinary"]
    bank = filters(ordinary, size, eps)
    idx = np.arange(WINDOW)
    plain = ordinary[1+idx[:, None]+idx[None, :]]
    responses = {k: diagonal(bank, v, plain) for k, v in data.items() if k != "ordinary"}

    def mean(name, unit):
        (x, dx), (y, dy) = (responses[name+"_"+tag] for tag in ("a", "b"))
        return unit*(1-(x+y)/2), abs(unit)*(dx+dy)/2

    if tilt is None:
        field, fe = np.sum([mean(f"cut{i}", 9/(2*s.UNIT)) for i in range(1, size)], axis=0)
    else:
        field, fe = mean("field", tilt)
    swap, se = mean("swap", s.RATE)
    cost = field+swap
    order = np.argsort(cost)
    j = order[0]
    separated = cost[j]+fe[j]+se[j] < np.min((cost-fe-se)[order[1:]])
    if not separated:
        raise ValueError("Unresolved lowest work")
    table = []
    for m in order:
        hits = {key: [float((1-x[m])/2), float(err[m]/2)]
                for key, (x, err) in responses.items() if key.startswith("hit_")}
        table.append(dict(phase=float(-np.angle(bank.nodes[m])/2),
                          radius=float(bank.radius[m]), field=float(field[m]),
                          exchange=float(swap[m]), work=float(cost[m]),
                          error=float(fe[m]+se[m]), hits=hits))
    # No record at or after 128 entered the filters or sign ratios.
    held = np.arange(2*WINDOW, len(ordinary))
    populations = bank.polynomials.T @ ordinary[:WINDOW]
    predicted = bank.nodes**held[:, None] @ populations
    return dict(lines=table, held_error=float(max(abs(predicted-ordinary[held]))))


def run():
    rows = []
    for f in s.FIELDS:
        for side, arm in enumerate(s.ARM):
            measured = records(f, side)
            tilt = None if f is None else (6*f+9)/(2*s.UNIT)
            row = infer(measured, len(arm), tilt)
            fine = infer(measured, len(arm), tilt, 1e-11)
            rows.append(dict(field=f, arm=arm, fine_error=fine["lines"][0]["error"], **row))
    return dict(manifest_sha256=s.waves.step.PIN, window=WINDOW, cases=rows)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
