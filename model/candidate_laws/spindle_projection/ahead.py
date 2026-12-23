"""An exact first-report forecast of a route and a later binary reading."""

from itertools import product
from typing import NamedTuple
import numpy as np
from scipy.special import erfi
from model.candidate_laws.chime import ports
from .travel import ADJ, BASE, advance, rays

ORDERS = np.asarray(list(product((-1, 1), repeat=3)))
MODELS = ("retained", "reset", "dephased", "stopped")


class Stars(NamedTuple):
    sites: np.ndarray
    edges: np.ndarray
    lower: np.ndarray
    basis: np.ndarray
    multiplier: np.ndarray


def stars(grid):
    """A centre can have only its own three inputs if every peer starts here."""
    peer = np.empty((grid.n, 3), int)
    index = np.empty_like(peer)
    first = np.empty_like(peer, bool)
    for k in (0, 1):
        ids = grid.pair[:, k], grid.slot[:, k]
        peer[ids] = grid.pair[:, 1 - k]
        index[ids] = np.arange(len(grid.pair))
        first[ids] = grid.slot[:, 1 - k] == 0
    chosen = []
    used = set()
    for c in np.flatnonzero(first.all(axis=1)):
        patch = {c, *peer[c]}
        if used.isdisjoint(patch):
            chosen.append(c)
            used.update(patch)
    sites = np.column_stack([chosen, peer[chosen]])
    edges = index[chosen]
    lower = sites[:, 0:1] < sites[:, 1:]
    freq, basis = np.linalg.eigh(ports.H[grid.port[edges]])
    gap = freq[..., :, None] - freq[..., None, :]
    # The positive half of a standard Gaussian has characteristic function
    # exp(-x^2/2) (1 + i erfi(x/sqrt(2))). Reverse the sign by conjugation.
    m = np.exp(-(gap**2) / 2) * (1 + 1j * erfi(gap / np.sqrt(2)))
    return Stars(sites, edges, lower, basis, m)


def branches(star, load):
    """All eight orders relative to the centre, with the index of the last arrival."""
    start = load[star.sites]
    a = np.broadcast_to(start[:, 0:1], (len(start), len(ORDERS)))
    asked = np.zeros_like(a, bool)
    last = np.zeros_like(a)
    for j in range(3):
        total = a + start[:, j + 1, None]
        new = total // 2 + (total % 2) * (ORDERS[:, j] > 0)
        asked |= new != a
        last = np.where((new != a) & (total % 2 == 1), j + 1, last)
        a = new
    return asked, last


def effects(star, links, last):
    """Pull the final analyser back through all contacts after the last exchange."""
    v = rays(star.sites[:, 0])
    e = (v[:, :, None] * v[:, None, :].conj())[:, None]
    for j in (2, 1, 0):
        arrived = last == j + 1
        outgoing = links[star.edges[:, j]]
        L = np.where(star.lower[:, j, None, None], outgoing, ADJ(outgoing))[:, None]
        # An incoming peer was turned in the opposite direction and carried
        # through L*. A hand already at the centre was just turned.
        x = np.where(arrived[:, :, None, None], L @ e @ ADJ(L), e)
        b = star.basis[:, j, None]
        m = star.multiplier[:, j, None]
        positive = np.where(arrived, ORDERS[:, j] > 0, ORDERS[:, j] < 0)
        phase = np.where(positive[:, :, None, None], m, m.conj())
        prior = b @ ((ADJ(b) @ x @ b) * phase) @ ADJ(b)
        e = np.where((last <= j + 1)[:, :, None, None], prior, e)
    return e


class Forecast(NamedTuple):
    sites: np.ndarray
    moved: np.ndarray
    negative: np.ndarray
    chance: np.ndarray
    plus: np.ndarray


def forecast(star, one, words, sign, mode):
    """Uses the fixed address graph and first readings only."""
    sites = star.sites
    ask, last = branches(star, one.load)
    e = effects(star, one.links, last)
    at = sites[np.arange(len(sites))[:, None], last]
    selected = words[at]
    turned = advance(selected, mode)
    reset = np.broadcast_to(advance(BASE, mode), selected.shape)

    def prob(v, mat=e):
        return np.sum(v.conj() * (mat @ v[..., None])[..., 0], axis=-1).real

    dephased = prob(turned[..., :3], e[..., :3, :3]) + prob(
        turned[..., 3:], e[..., 3:, 3:]
    )
    p = np.stack([prob(turned), prob(reset), dephased, prob(selected)], axis=-1)
    if not np.all((p >= -1.0e-10) & (p <= 1 + 1.0e-10)):
        raise ValueError("invalid effect")
    path = ask[..., None] & (last[..., None] == np.arange(4))
    return Forecast(
        sites,
        one.route.hops[sites] > 0,
        sign[sites] < 0,
        path.mean(axis=1),
        np.einsum("ijk,ijm->ikm", path, p) / 8,
    )


def reveal(pred, two, second_sign):
    """The outcome is the source and sign, or no qualifying reading."""
    end = pred.sites[:, 0]
    origin = two.origin[end]
    actual = (origin[:, None] == pred.sites) & two.read[end, None]
    if not np.array_equal(actual.sum(axis=1), two.read[end]) or np.any(
        actual & (pred.chance <= 0)
    ):
        raise ValueError("impossible second route")
    mask = pred.moved & pred.negative
    hits = actual & mask
    i, j = np.where(hits)
    p = pred.plus[i, j] / pred.chance[i, j, None]
    return (
        np.sum(pred.chance * mask, axis=1),
        hits.any(axis=1),
        dict(
            y=second_sign[end[i]] > 0,
            twice=j > 0,
            **dict(zip(MODELS, p.T, strict=True))
        ),
    )
