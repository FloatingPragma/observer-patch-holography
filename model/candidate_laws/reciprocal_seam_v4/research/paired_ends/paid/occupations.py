"""Small independent replay in the site occupations rather than the energy basis."""

from itertools import combinations

import numpy as np
from scipy import sparse
from scipy.linalg import block_diag
from scipy.sparse.linalg import expm_multiply

from .. import guide


def seats(modes, load):
    return list(combinations(range(modes), load))


def one_body(words, h):
    """Lift a directed one-particle matrix with the canonical ordered signs."""
    lookup = {word: i for i, word in enumerate(words)}
    out = sparse.dok_matrix((len(words), len(words)), dtype=complex)
    for col, word in enumerate(words):
        for old, i in enumerate(word):
            others = word[:old]+word[old+1:]
            for j in np.flatnonzero(h[:, i]):
                if j in others:
                    continue
                new = tuple(sorted((*others, j)))
                sign = (-1)**(old+new.index(j))
                out[lookup[new], col] += sign*h[j, i]
    return out.tocsr()


def slater(words, columns):
    return np.array([np.linalg.det(columns[list(word)]) for word in words])


def two_arms(a, b):
    return sparse.kron(a, sparse.eye(b.shape[0]))+sparse.kron(sparse.eye(a.shape[0]), b)


def site_check(n=2, *, spins=1, filled=True, counts=2, detuning=0., offset=0.):
    """Use up to four orbitals in each arm. Include every occupation and tag."""
    size = 2*n*spins
    if spins not in (1, 2) or not 1 <= size <= 4:
        raise ValueError("Small site replay only")
    stride = 3-spins
    h = guide.matrix(n)[::stride, ::stride]
    negative, ports = np.linalg.eigh(h)
    d = size//2
    sea = ports[:, :d]
    extra = ports[:, d]
    hole = ports[:, d-1]
    if not negative[d-1] < 0 < negative[d]:
        raise ValueError("No spectral separation")
    if filled:
        # Order the seats A,L on one arm and R,B on the other.
        hh = block_diag(h, h)
        hop = np.zeros_like(hh)
        hop[size:, :size] = np.eye(size)
        wa, wb = (seats(2*size, k) for k in (size+1, size-1))
        free = two_arms(one_body(wa, hh), one_body(wb, hh))
        # A common fee on the two charged banks versus a one-sided field step.
        left = sparse.diags([sum(i >= size for i in w)-d for w in wa], dtype=float)
        right = sparse.diags([sum(i < size for i in w)-d for w in wb], dtype=float)
        free = free+two_arms((offset+detuning)*left, offset*right)
        op = sparse.kron(one_body(wa, hop), one_body(wb, hop))
        starts, ends = [], []
        for words, first, second in (
            (wa, np.column_stack((sea, extra)), sea), (wb, sea, sea[:, :-1]),
        ):
            starts.append(slater(words, block_diag(first, second)))
            ends.append(slater(words, block_diag(second, first)))
        initial, target = np.kron(*starts), np.kron(*ends)
    else:
        # The two tags have a powered pair of positions, or both are idle.
        w = seats(size, d)
        left, right = seats(size, d+1), seats(size, d-1)
        charged = two_arms(one_body(w, h), one_body(w, h))
        at_rest = two_arms(one_body(left, h), one_body(right, h))
        tags = two_arms(sparse.csr_matrix(h), sparse.csr_matrix(-h.T))
        power = two_arms(charged, tags)
        free = sparse.block_diag([power, at_rest]).tocsr()
        op = sparse.dok_matrix(free.shape, dtype=complex)
        start = power.shape[0]
        for x, u in enumerate(w):
            for y, v in enumerate(w):
                for i, j in ((i, j) for i in range(size) if i not in u for j in v):
                    a, b = tuple(sorted((*u, i))), tuple(k for k in v if k != j)
                    row = left.index(a)*len(right)+right.index(b)
                    col = ((x*len(w)+y)*size+i)*size+j
                    op[start+row, col] = (-1)**(a.index(i)+v.index(j)+d)
        op = op.tocsr()
        blank = slater(w, sea)
        launch = np.kron(np.kron(blank, blank), np.kron(extra, hole.conj()))
        final = np.kron(slater(left, np.column_stack((sea, extra))), slater(right, sea[:, :-1]))
        initial = np.r_[launch, np.zeros(len(final))]
        target = np.r_[np.zeros(len(launch)), final]
    joint = (op+op.conj().T).tocsr()
    commutator = sparse.linalg.norm(free @ joint-joint @ free)
    evolved = expm_multiply(-1j*counts*(free+guide.RATE*joint), initial)
    switch = -guide.RATE*np.vdot(evolved, joint @ evolved).real
    change = np.vdot(evolved, free @ evolved).real-np.vdot(initial, free @ initial).real
    return dict(commutator=commutator, hit=abs(np.vdot(target, evolved))**2,
                free_change=change, switch=switch,
                unchanged=abs(np.vdot(initial, evolved))**2,
                total=np.vdot(evolved, evolved).real)
