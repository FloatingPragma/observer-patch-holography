"""Independent Loom decoder. No gauge state, detector values or random seed."""
from collections import defaultdict
from typing import NamedTuple

import numpy as np

from ..chime import ports, sphere
from ..unison_weave.law import FACE, colours

H = S = 1/3
Y = 1j*np.diag([1/3]*3+[-1/2]*2)
RESET = np.array([1., 0., 0., 1., 0.], complex)/np.sqrt(2)


class Layout(NamedTuple):
    n: int
    corners: int
    pair: np.ndarray
    slot: np.ndarray
    port: np.ndarray
    rings: list
    visits: list


def layout(info):
    """Rebuild address order, oriented dual faces and a latest legal scheduling."""
    faces, peers = info["faces"], info["partners"]
    n = len(faces)
    incidence, sites = defaultdict(list), defaultdict(list)
    for a, f in enumerate(faces):
        for k, v in enumerate(f):
            incidence[tuple(sorted((v, f[k-1])))].append(a)
            sites[v].append(a)
    sides = sorted(incidence)
    pair = np.asarray([incidence[s] for s in sides])
    left, right = pair.T
    index = {tuple(row): e for e, row in enumerate(pair)}
    if len(index) != len(pair) or np.any(left >= right):
        raise ValueError("ambiguous address order")
    slot = np.asarray([(peers[a].index(b), peers[b].index(a)) for a, b in pair])
    c = colours(info["level"])
    ends = np.asarray(sides).T
    port = FACE[(c[ends[0]] ^ c[ends[1]]) - 1]
    # Peel the last pending slot at both homes, then reverse the stages.
    remaining = np.full(n, 2)
    stages = []
    while np.any(remaining >= 0):
        ready = np.flatnonzero((remaining[left] == slot[:, 0]) &
                               (remaining[right] == slot[:, 1]))
        if not len(ready):
            raise ValueError("inconsistent appointment order")
        remaining[pair[ready].ravel()] -= 1
        stages.append(ready)
    circuits = defaultdict(list)
    for v in range(len(sites)):
        around = set(sites[v])
        path = [min(around)]
        while len(path) < len(around):
            path.append(min((set(peers[path[-1]]) & around) - set(path)))
        steps = list(zip(path, path[1:]+path[:1]))
        ids = [index[min(i, j), max(i, j)] for i, j in steps]
        circuits[len(ids)].append((v, ids, [i > j for i, j in steps]))
    rings = [tuple(map(np.asarray, zip(*group))) for group in circuits.values()]
    return Layout(n, len(sites), pair, slot, port, rings, stages[::-1])


def adjoint(a):
    return a.swapaxes(-1, -2).conj()


def loops_and_gradient(mesh, U):
    """Wilson traces and right derivatives by prefix and suffix products."""
    traces = np.empty((mesh.corners, 4))
    total = np.zeros_like(U)
    for corners, ids, backwards in mesh.rings:
        links = U[ids]
        m = ids.shape[1]
        links[backwards] = adjoint(links[backwards])
        prefix = [np.eye(5)]
        for k in range(m):
            prefix.append(links[:, k] @ prefix[-1])
        loop = prefix[-1]
        a = loop[:, :3, :3].trace(axis1=1, axis2=2)
        b = loop[:, 3:, 3:].trace(axis1=1, axis2=2)
        traces[corners] = np.column_stack([a.real, a.imag, b.real, b.imag])
        suffix = np.eye(5)
        terms = np.empty_like(links)
        for k in reversed(range(m)):
            rest = prefix[k] @ suffix
            step = links[:, k]
            terms[:, k] = np.where(backwards[:, k, None, None],
                                    -step @ rest, rest @ step)
            suffix = suffix @ step
        np.add.at(total, ids, terms * (6/m))
    # Block diagonal input. Remove Hermitian part and the common trace.
    anti = (total - adjoint(total))/2
    common = anti.trace(axis1=1, axis2=2)/5
    return traces, anti - common[:, None, None]*np.eye(5)


def drift(E):
    """Scale each generator to infinity norm <= 1/2, Taylor expand and square."""
    raw = H * E
    norm = np.linalg.norm(raw, ord=np.inf, axis=(1, 2))
    scales = np.ceil(np.log2(np.maximum(1., 2*norm))).astype(int)
    small = raw / np.exp2(scales[:, None, None])
    out = eye = np.eye(5)
    for k in range(16, 0, -1):
        out = eye + (small @ out) / k
    for k in range(scales.max()):
        selected = scales > k
        v = out[selected]
        out[selected] = v @ v
    return out


def pulses(generators, z):
    a = z[:, None, None]
    return np.eye(5) + 1j*np.sin(a)*generators + (np.cos(a)-1)*(generators @ generators)


def hands(mesh, words, turns, U, exchange, ask, carry):
    words[:, 3:] *= np.exp(-1j*np.pi/6)
    for edges in mesh.visits:
        i, j = mesh.pair[edges].T
        words[i] = (turns[edges] @ words[i, :, None])[..., 0]
        words[j] = (adjoint(turns[edges]) @ words[j, :, None])[..., 0]
        moved = edges[exchange[edges]]
        if len(moved):
            a, b = mesh.pair[moved].T
            if carry:
                words[a], words[b] = ((adjoint(U[moved]) @ words[b, :, None])[..., 0],
                                      (U[moved] @ words[a, :, None])[..., 0])
            else:
                words[a], words[b] = words[b], words[a]
    active = np.flatnonzero(ask)
    amplitude = words[active, 0] + np.where(active % 2, -1j, 1)*words[active, 3]
    prob = np.abs(amplitude)**2/2
    if not np.isfinite(prob).all() or np.any(prob > 1+1e-9):
        raise ArithmeticError("lost hand normalization")
    words[active] = RESET
    return np.minimum(prob, 1.)


def divergence(mesh, U, E):
    out = np.zeros((mesh.n, 5, 5), complex)
    np.add.at(out, mesh.pair[:, 0], E)
    np.add.at(out, mesh.pair[:, 1], -U @ E @ adjoint(U))
    return out


def replay(info, tape, signs, *, force=1., source=1., carry=True, initial=True,
           stop=None, report=False, central_only=False):
    """Predict active readings using opening contrasts, transactions and read mask."""
    mesh = layout(info)
    t = info["passes"] if stop is None else min(stop, info["passes"])
    lo, hi = tape["lo"][:t], tape["hi"][:t]
    z = np.sqrt(S)/2 * (lo-hi)
    mask = np.asarray(signs)[:t] != 0
    if t < 0 or z.shape != (t, len(mesh.pair)) or mask.shape != (t, mesh.n):
        raise ValueError("incomplete prefix")
    codes = sphere._codes(info).reshape(mesh.n, info["passes"], 3)[:, :t].astype(int)
    if not np.array_equal(mask.T, np.any(codes//27 != codes//3 % 3, axis=2)):
        raise ValueError("wrong trigger mask")
    opening = np.asarray(info["initial_loads"])
    generators = ports.H[mesh.port]
    left = mesh.pair[:, 0]
    rays = np.tile(RESET, (mesh.n, 1))
    E = np.zeros_like(generators)
    U = E + np.eye(5)
    out = dict(loop=np.empty((t, mesh.corners, 4)), electric=np.empty_like(z),
               prob=np.zeros((t, mesh.n)), gauss_max=0.)
    if report:
        out["U"] = np.empty((t, *U.shape), complex)
    for k in range(t):
        turns = pulses(generators, z[k])
        if k == 0 and initial:
            U = turns.copy()
        if report:
            out["U"][k] = U
        out["loop"][k], gradient = loops_and_gradient(mesh, U)
        if central_only:
            coefficient = gradient[:, :3, :3].trace(axis1=1, axis2=2).imag
            gradient = coefficient[:, None, None]*Y
        code = codes[left, k, mesh.slot[:, 0]]
        gain = code//3 % 3 - code//27
        swap = (gain != 0) & ((code//27 + code//9 % 3) % 2 == 1)
        out["prob"][k, mask[k]] = hands(mesh, rays, turns, U, swap, mask[k], carry)
        E += source*gain[:, None, None]*Y - H*force*gradient
        out["electric"][k] = E[:, :3, :3].trace(axis1=1, axis2=2).imag
        U = U @ drift(E)
        charge = codes[:, k, 2]//3 % 3 - opening
        gap = divergence(mesh, U, E) - charge[:, None, None]*Y
        err = np.linalg.norm(gap, axis=(1, 2)).max()
        if not np.isfinite(err):
            raise ArithmeticError("nonfinite field")
        out["gauss_max"] = max(out["gauss_max"], float(err))
    return out
