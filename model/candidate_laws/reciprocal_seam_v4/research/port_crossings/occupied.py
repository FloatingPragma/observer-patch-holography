"""Compare the route-defined source and guide matrices against the occupied receiver."""

from math import sqrt

import numpy as np
from scipy.sparse import bmat, csr_matrix, eye, kronsum
from scipy.sparse.linalg import expm_multiply

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..balanced_tip.contact import Tip
from ..electric_source import source as electric
from ..open_guide.words import Book
from ..pair_guide import plan, source
from ..port_motion import ports
from .tree import Tree


def edges(n, links):
    """Single-seat settings. A bridge subtracts opposite phase choices at equal gain."""
    for r in range(3):
        start = 2*n*r
        hand = 1 if r != 1 else -1
        for i, j in zip(*np.nonzero(links), strict=True):
            gain = RATE/np.count_nonzero(links[:, i])
            yield start+i, start+n+j, hand*gain, hand*links[j, i]
        if r:
            for i in range(2*n):
                gain = -RATE if (r == 1) == (i < n) else RATE
                for direction in (1, -1):
                    yield start-2*n+i, start+i, gain*direction/2, direction


def field(side, n, settings):
    """The actual balanced branches at the source, conjugated on the right."""
    values = np.zeros(6*n)
    if settings is None:
        settings = ((1, -2, 0), (3, 1, -1))[side]
    for r, f in enumerate(settings):
        t = Tip(np.arange(2), r % 2, f, 3)
        low, high = t.records
        values[(2*r+1)*n:(2*r+2)*n] = (high.cost-low.cost)/PHASE_DENOMINATOR
    return values


def matrix(tree, side, words, links, settings=None):
    """Assemble a complete sector, retaining its diagonal relative to empty contacts."""
    n = len(links)
    if tree.size != 6*n:
        raise ValueError("Seat count disagrees with the contact list")
    index = {int(word): k for k, word in enumerate(words)}
    h = np.zeros((len(words), len(words)), complex)
    delta = field(side, n, settings)
    terms = list(edges(n, links))
    for word, k in index.items():
        h[k, k] = sum(value for i, value in enumerate(delta) if word & (1 << i))
        for i, j, gain, u in terms:
            updated, phase = tree.swap(word, int(i), int(j), u)
            h[k, k] += gain
            h[index[updated], k] -= gain*phase
    return h


def insert(tree, off, on, s):
    """The root can deliver to either outer contact."""
    result = np.zeros((len(on.words), len(off.words)))
    for k, w in enumerate(map(int, off.words)):
        for i in (s, s+4):
            if not w & (1 << i):
                result[on.labels[w | (1 << i)], k] = tree.leg(w, i)/sqrt(2)
    return result


def rotate(tree, book):
    """Interfere the two outer homes and the two outer tips using the actual route."""
    result = np.eye(len(book.words))
    for i in (0, 1):
        for k, w in enumerate(map(int, book.words)):
            if w & (1 << i) and not w & (1 << (i+4)):
                target, phase = tree.transfer(w, i, i+4)
                j = book.labels[target]
                result[[k, j]] = (np.array([[1, phase], [-phase, 1]]) @ result[[k, j]])/sqrt(2)
    return result


def guide(side, *, repeated=False, settings=None):
    """The 72 one-stock columns. Higher fillings follow from the route identity."""
    q = 3 if side else -3
    return matrix(Tree(72, q, repeated=repeated), side, [1 << i for i in range(72)],
                  ports.links(q), settings)


class Launch:
    """The insertion and the occupied dynamics use the same local order rule."""

    def __init__(self, *, repeated=False):
        blank, full = self.books = (Book(2, 0), Book(2, 1))
        self.trees = [Tree(6, q, repeated=repeated) for q in (-3, 3)]
        self.blocks = []
        self.modes = []
        self.rotations = []
        for side, tree in enumerate(self.trees):
            self.blocks.append([matrix(tree, side, b.words, np.ones((1, 1)))
                                for b in self.books])
            self.modes.append([insert(tree, blank, full, i) for i in (0, 1)])
            self.rotations.append([rotate(tree, b) for b in self.books])
        self.add = np.kron(*(m[0] for m in self.modes))

    def generator(self, drop):
        top, bottom = electric.supply(drop)
        change = (electric.square(top)-electric.square(bottom))/PHASE_DENOMINATOR
        blocks = [kronsum(csr_matrix(r), csr_matrix(l), format="csr")
                  for l, r in zip(*self.blocks, strict=True)]
        link = csr_matrix(source.connector()*self.add)
        return bmat([[blocks[0]+change*eye(blocks[0].shape[0]), link.T],
                     [link, blocks[1]]], format="csr")

    def emit(self, drop):
        a, b = [len(k.words) for k in self.books]
        initial = np.zeros(a*a+b*b)
        initial[(a+1)*self.books[0].labels[12]] = 1.
        out = expm_multiply(-1j*plan.COUNT*self.generator(drop), initial)
        return out[:a*a].reshape(a, a), out[a*a:].reshape(b, b)

    def receive(self, emitted, side):
        """Report even the fraction outside the expected single-stock output."""
        y = emitted.T if side else emitted
        x = self.rotations[side][1] @ (y/np.linalg.norm(y))
        book = self.books[1]
        ids = book.words[book.words % 4 == 1]
        z = np.stack([x[book.labels[ids]], x[book.labels[ids+1]]]).reshape(2, -1)
        mask = book.occupied[:, :2].sum(axis=1) != 1
        return z, float(np.linalg.norm(x[mask])**2)
