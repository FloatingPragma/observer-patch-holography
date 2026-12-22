"""Project the same generator onto the four-occupation pentagon, including its face."""

from dataclasses import dataclass
from itertools import combinations

import numpy as np
from scipy.sparse import csr_matrix, diags, eye

from .......wilson.geometry import load_sphere
from ......law import hopping
from .....law import charges, prices
from ...words import FULL, STRENGTH
from ..preparation import check_domain
from .field import Boundary, boundary


# Adjacent even and odd columns are the two parities of a slot.
SITES = np.arange(10)//2
KERNEL = np.eye(5)+(np.roll(np.eye(5), 1, axis=1)+np.roll(np.eye(5), -1, axis=1))/3
WORDS = np.zeros((210, 10), dtype=int)
for row, indices in enumerate(combinations(range(10), 4)):
    WORDS[row, list(indices)] = 1
COUNTS = WORDS.reshape(-1, 5, 2).sum(axis=2)


def contractions():
    """Matrix of each annihilator from four to three occupied modes."""
    targets = {v: i for i, v in enumerate(combinations(range(10), 3))}
    data, rows, columns = [], [], []
    for col, word in enumerate(combinations(range(10), 4)):
        for place, j in enumerate(word):
            rows.append(j*len(targets)+targets[word[:place]+word[place+1:]])
            columns.append(col)
            data.append((-1)**place)
    return csr_matrix((data, (rows, columns)), shape=(10*len(targets), len(WORDS)))


DROP = contractions()


def second(matrix):
    """Second quantization J on the active exterior power."""
    from scipy.sparse import kron
    return DROP.T @ kron(csr_matrix(matrix), eye(120), format="csr") @ DROP


def lift(matrix, electric):
    """Restore the unique link shifts of at most two hops per matrix entry."""
    term = matrix.tocoo()
    delta = (electric[term.col, 0]-electric[term.row, 0]) % 13
    # At least three unchanged links fix the translation of the circulation label.
    shift = np.median((delta+6) % 13-6, axis=1).astype(int)
    if np.any(np.sum((delta-shift[:, None]) % 13 != 0, axis=1) > 2):
        raise ValueError("A transition cannot use only two hops")
    label = np.arange(13)
    rows = (13*term.row[:, None]+(label+shift[:, None]) % 13).ravel()
    cols = (13*term.col[:, None]+label).ravel()
    size = 13*len(WORDS)
    return csr_matrix((np.repeat(term.data, 13), (rows, cols)), shape=(size, size))


def active(t, ring, mass):
    """Active one-body operator and exchange through the frozen occupied modes."""
    up = 2*np.array(ring)
    endpoints = t[up, :][:, up].toarray()
    matter = np.kron(endpoints, [[0., 1.], [1., 0.]])+np.diag([-mass, mass]*5)
    parts = [matter*((SITES[:, None] == x)*.5+(SITES[None, :] == x)*.5) for x in range(5)]
    # Only ordinary spectators can be reached from the opposite active parity.
    outside = np.ones(t.shape[0])
    outside[up] = 0.
    through = t[up, :] @ diags(outside) @ t[:, up]
    exchange = np.zeros_like(matter)
    exchange[1::2, 1::2] = through.toarray()*(5/3+KERNEL)/4
    return parts, exchange


@dataclass(frozen=True)
class World:
    rim: Boundary
    electric: np.ndarray
    generator: csr_matrix
    up_links: np.ndarray


def world(net, final, repair, *, spread, field_kernel=None):
    """All scalar offsets common to the whole sector can be dropped."""
    r = check_domain(net, final, repair)
    rim = boundary(net, charges(repair.branch)[3], spread)
    electric = rim.links(COUNTS)
    t = hopping(load_sphere(net.level))
    m, s, h = STRENGTH[6]*r, FULL*r, repair.coupling
    parts, exchange = active(t, rim.ring, m)
    # The trace of the common spectators shared at an active home.
    tau = -2*s+5*m/3
    scale = 1-h*tau
    terms = [second(a) for a in parts]
    material = scale*sum(terms)+h*second(exchange)
    if h:
        for i, j in zip(*np.nonzero(KERNEL), strict=True):
            normal = terms[i] @ terms[j]-second(parts[i] @ parts[j])
            material -= h*KERNEL[i, j]/2*normal
    result = lift(material, electric)

    # The incident exterior flux is fixed. Internal prices include both ends.
    price = prices()[electric]
    fields = ((price+np.roll(price, 1, axis=2))/2 @ KERNEL)+rim.field
    result += diags(scale*price.sum(axis=2).ravel())
    if h:
        for i, term in enumerate(terms):
            factor = diags(fields[:, :, i].ravel())
            k = lift(term, electric)
            result -= h/2*(factor @ k+k @ factor)

    # A magnetic face character changes all five residues by one.
    row = np.arange(result.shape[0])
    col = 13*(row//13)+(row+1) % 13
    shift = csr_matrix((np.ones(len(row)), (row, col)), shape=result.shape)
    face = scale*eye(len(row))-h/3*lift(sum(terms), electric)
    result -= .5*(shift+shift.T) @ face
    if field_kernel is not None and h:
        # rim.field uses G = I + adjacency/3. Replace the self coefficient
        # on the fixed outward half price. Retain the full neighbour share.
        b = field_kernel.neighbour
        exterior = b*rim.field+(field_kernel.self_weight-b)*prices()[rim.outward]/2
        internal = ((price+np.roll(price, 1, axis=2))/2).reshape(-1, 5)
        result -= h/2*field_kernel.correction(internal, -.5*(shift+shift.T), exterior)
    if np.max(abs((result-result.getH()).data), initial=0.) > 1e-10:
        raise ArithmeticError("The projection is not Hermitian")
    up = 2*np.array(rim.ring)
    links = t[up, :][:, up].toarray()[np.arange(5), (np.arange(5)+1) % 5]
    return World(rim, electric, result.tocsr(), links)
