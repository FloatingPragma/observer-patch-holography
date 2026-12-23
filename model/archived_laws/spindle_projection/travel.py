"""Trace from delivered comparisons. The first report can stand alone."""

from typing import NamedTuple
import numpy as np
from model.candidate_laws.chime import ports, sphere
from model.candidate_laws.unison_spindle import clock
from model.candidate_laws.unison_loom import reader

ADJ = reader.adjoint
BASE = reader.RESET
OMEGA = {
    "spindle": np.array([0.0, 1.0, clock.RHO]) * np.pi / 2,
    "loom": np.array([0.0, 0.0, 1.0]) * np.pi / 2,
}


def rays(homes):
    v = np.tile(BASE, (len(homes), 1))
    v[:, 3] *= np.where(homes % 2, 1j, 1)
    return v


def resolve(words):
    """Three frequency components, retaining correlations within each."""
    out = np.zeros((*words.shape, 3), complex)
    out[..., :3, 0] = words[..., :3] @ clock.AXIS
    out[..., :3, 1] = words[..., :3] - out[..., :3, 0]
    out[..., 3:, 2] = words[..., 3:]
    return out


def advance(words, mode):
    return resolve(words) @ np.exp(-1j * OMEGA[mode] / 3)


class Route(NamedTuple):
    origin: np.ndarray
    hops: np.ndarray
    read: np.ndarray
    matrix: np.ndarray
    gain: np.ndarray


def route(grid, codes, turn, link):
    """Move a basis. For every endpoint return its unique origin."""
    code = codes[grid.pair[:, 0], grid.slot[:, 0]]
    gain = code // 3 % 3 - code // 27
    moved = ((code // 27 + code // 9 % 3) % 2 == 1) & (gain != 0)
    active = (codes // 27 != codes // 3 % 3).any(axis=1)
    origin = np.arange(grid.n)
    hops = np.zeros(grid.n, int)
    op = np.tile(np.eye(5, dtype=complex), (grid.n, 1, 1))
    for stage in grid.visits:
        a, b = grid.pair[stage].T
        op[a] = turn[stage] @ op[a]
        op[b] = ADJ(turn[stage]) @ op[b]
        crossed = stage[moved[stage]]
        i, j = grid.pair[crossed].T
        u = link[crossed]
        op[i], op[j] = ADJ(u) @ op[j], u @ op[i]
        origin[i], origin[j] = origin[j], origin[i]
        hops[i], hops[j] = hops[j] + 1, hops[i] + 1
    if np.any((hops > 0) & ~active):
        raise ValueError("missed crossing")
    return Route(origin, hops, active, op, gain)


class First(NamedTuple):
    links: np.ndarray
    route: Route
    load: np.ndarray
    homes: np.ndarray


def first(grid, codes, delta):
    turn = reader.pulses(ports.H[grid.port], delta * np.sqrt(reader.S) / 2)
    result = route(grid, codes, turn, turn)
    _, g = reader.loops_and_gradient(grid, turn)
    links = turn @ reader.drift(result.gain[:, None, None] * reader.Y - reader.H * g)
    return First(links, result, codes[:, -1] // 3 % 3, np.arange(grid.n))


def memory(one, sign, mode):
    """Hypotheses for the first conditional output, never accessed in the simulator."""
    if (
        not np.array_equal(sign != 0, one.route.read)
        or not np.isin(sign, (-1, 0, 1)).all()
    ):
        raise ValueError("first read mask")
    incoming = one.route.matrix @ advance(BASE, mode)
    axis = rays(one.homes)
    # Subtract the measured component from the 0,3 plane.
    projection = axis * np.sum(axis.conj() * incoming, axis=1, keepdims=True)
    words = np.where((sign > 0)[:, None], axis, incoming - projection)
    words[sign == 0] = incoming[sign == 0]
    norm = np.linalg.norm(words, axis=1)
    if not np.all(np.isfinite(norm) & (norm > 0)):
        raise ValueError("null output")
    return words / norm[:, None]


def second(grid, one, codes, delta):
    turn = reader.pulses(ports.H[grid.port], delta * np.sqrt(reader.S) / 2)
    result = route(grid, codes, turn, one.links)
    if not np.array_equal(codes[:, 0] // 27, one.load):
        raise ValueError("unmatched reports")
    return result


def two_codes(grid, info):
    return (
        sphere._codes(info).reshape(grid.n, -1, 3)[:, :2].astype(int).transpose(1, 0, 2)
    )


def observations(one, two, words, signs, mode):
    if not np.array_equal(signs[1] != 0, two.read):
        raise ValueError("second read mask")
    selected = two.read & (one.route.hops[two.origin] > 0)
    end = one.homes[selected]
    start = two.origin[end]
    q = (ADJ(two.matrix[end]) @ rays(end)[..., None])[..., 0]
    coeff = (q.conj()[:, :, None] * resolve(words[start])).sum(axis=1)
    a = coeff * np.exp(-1j * OMEGA[mode] / 3)
    return dict(
        home=start,
        twice=two.hops[end] > 0,
        negative=signs[0, start] < 0,
        word=words[start],
        y=signs[1, end] > 0,
        q=q,
        coeff=coeff,
        retained=abs(a.sum(axis=1)) ** 2,
        reset=abs(q.conj() @ advance(BASE, mode)) ** 2,
        dephased=abs(a[:, 0] + a[:, 1]) ** 2 + abs(a[:, 2]) ** 2,
        stopped=abs(coeff.sum(axis=1)) ** 2,
    )
