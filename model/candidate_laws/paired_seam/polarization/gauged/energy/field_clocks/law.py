"""The added quadratic field term on the same links, plus two controls."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import diags, issparse

from ...law import ORDER, prices
from ..settling.movement.preparation import check_domain
from ..settling.words import HAND


@dataclass(frozen=True)
class Kernel:
    """Self weight and three times the weight per neighbouring home."""

    self_weight: float
    neighbour: float

    def __post_init__(self):
        if not (abs(self.self_weight) <= 1 and abs(self.neighbour) <= 1):
            raise ValueError("Outside the field norm bound")

    def share(self, net, f):
        return self.self_weight*f+self.neighbour*f[net.neighbours].mean(axis=1)

    def correction(self, internal, magnetic, exterior):
        """Project F K F on one free face, up to a scalar.

        internal is the electric contribution on that face by word and site.
        exterior is K applied to the fixed price profile, evaluated on the face.
        Products include the noncommuting face shift in both orders.
        """
        length = len(exterior)
        if internal.shape != (magnetic.shape[0], length) or length not in (5, 6):
            raise ValueError("Mismatched field shares")
        diagonal = diags if issparse(magnetic) else np.diag
        shares = [diagonal(x)+magnetic/length for x in internal.T]
        result = 0*magnetic
        for j, a in enumerate(shares):
            k = self.self_weight*a+self.neighbour/3*(shares[j-1]+shares[(j+1) % length])
            result += a @ k + 2*exterior[j]*a
        return result


ORIGINAL = Kernel(0., 0.)
SQUARE = Kernel(1., 1.)
MATCHED = Kernel(-2/3, 1.)


def faces(net, length=5):
    """Home 0 hosts the field readout. Leave its own star clear of the source."""
    if length not in (5, 6):
        raise ValueError("Only pentagons and hexagons are booked")
    face = next(f for f in net.loops if len(f) == length and 0 in f)
    i = face.index(0)
    face = face[i:]+face[:i]
    if any(len(set(net.neighbours[x]) & set(face)) != 2 for x in face):
        raise ValueError("The test face has a chord")
    outside = set(face).union(net.neighbours[0])
    sources = {}
    for trial in net.loops:
        if len(trial) == 6 and not outside.intersection(trial):
            joins = sum(len(set(net.neighbours[x]).intersection(trial)) for x in face)
            sources.setdefault(joins, trial)
            if 0 in sources and 1 in sources:
                return face, sources[1], sources[0]
    raise ValueError("Missing source or distant control")


def profile(net, *loops):
    """Construct both copies of every link, checking charge and reciprocal contacts."""
    links = np.zeros_like(net.neighbours, dtype=int)
    for face, amount in loops:
        for x, y in zip(face, face[1:]+face[:1], strict=True):
            links[x, tuple(net.neighbours[x]).index(y)] += amount
            links[y, tuple(net.neighbours[y]).index(x)] -= amount
    if np.any(links.sum(axis=1) % ORDER):
        raise ValueError("Nonzero change of charge")
    return prices()[links % ORDER].sum(axis=1)/2


def generator(net, final, repair, kernel, face, background, word):
    """Keep the loop coherent. All 13 circulations are accessible."""
    r = check_domain(net, final, repair)
    sites = list(face)
    if np.any(background[sites]):
        raise ValueError("The source intersects the probe")
    h = repair.coupling
    e = np.stack([profile(net, (face, u))[sites] for u in range(ORDER)])
    shift = np.roll(np.eye(ORDER), 1, axis=0)
    magnetic = -(shift+shift.T)/2
    field = np.diag(e.sum(axis=1))+magnetic
    # The matter expectation is uniform on the chosen word.
    k = -np.sign(final[0].counter)*r*HAND[word]
    exterior = kernel.share(net, background)[sites]
    basis = kernel.correction(e, magnetic, exterior)
    result = (1-2*h*k)*field-h/2*basis
    if np.max(abs(result-result.T)) > 1e-12:
        raise ArithmeticError("The field block must be Hermitian")
    return result-result[0, 0]*np.eye(ORDER)
