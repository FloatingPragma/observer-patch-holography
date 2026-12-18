"""Two exact reductions with the gauge constraint solved in the flux basis."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.linalg import expm_multiply

from .echo import RESIDUES
from .law import ANGLE, ORDER, prices


def panel(t, homes, spins):
    """Cut external hops, keep on-site terms. A single spin is a changed instrument."""
    ix = [2*x+i for x in homes for i in range(spins)]
    return t[ix][:, ix].toarray()


@dataclass(frozen=True)
class Physical:
    generator: csr_matrix
    number: np.ndarray
    fields: np.ndarray
    occupancy: np.ndarray
    fluxes: int

    def turn(self, state, step):
        return expm_multiply((-1j*step) * self.generator, state)

    def transfer(self, state):
        # The launch mode is first in the ordering. The reference compensates at 0.
        groups = state.reshape(-1, self.fluxes, *state.shape[1:])
        return groups[np.arange(len(groups)) ^ 1].reshape(state.shape)

    def levels(self, number):
        ix = np.flatnonzero(self.number == number)
        return np.linalg.eigvalsh(self.generator[ix][:, ix].toarray())

    def launch(self):
        """Half full everywhere. Reverse the parity preparation beyond home zero."""
        h = int(self.number.max())//2
        local = (1 << (h//self.occupancy.shape[1]))-1
        word = local + (((1 << h)-1-local) << h)
        state = np.zeros(len(self.number), complex)
        state[word*self.fluxes] = 1
        return state

    def tilt(self, state, step):
        """Parity difference along minus Y, with a fair coin on double or empty."""
        u = self.turn(state, step)
        h = int(self.number.max())//2
        words = np.arange(len(u)//self.fluxes)
        first = words[(words % 2 == 1) & ((words >> h) % 2 == 0)]
        sign = np.array([(-1)**((int(w) % (1 << h)) >> 1).bit_count() for w in first])
        blocks = u.reshape(-1, self.fluxes)
        other = blocks[first - 1 + (1 << h)]
        return float(.5 - np.vdot(blocks[first], sign[:, None]*other).imag)

    def transfer_echo(self, state, step):
        u = self.turn(state, step)
        delta = self.transfer(u) - self.turn(self.transfer(state), step)
        return float(np.vdot(delta, delta).real/4)

    def ports(self, state, step):
        """Four forward arms using only local number phases and a link shift."""
        u = self.turn(state, step)
        phase = 1 - 2*((np.arange(len(state))//self.fluxes) % 2)
        delta = phase*u - self.turn(phase*state, step)
        v = np.exp(1j*ANGLE*(np.outer(self.occupancy[:, 1], RESIDUES)
                             - self.fields[:, :1]))
        w = v*u[:, None]
        out = phase[:, None]*self.turn(w, step) - self.turn(
            phase[:, None]*w + v*delta[:, None], step)
        ports = np.sum(abs(out)**2, axis=0)/16
        return dict(zip(RESIDUES, ports.tolist(), strict=True))


def physical(t, homes, p, mass, gauge):
    """One component, open pair or closed pentagon, all occupations and fluxes."""
    h = len(t)
    if (homes not in (2, 5) or h not in (homes, 2*homes) or h > 5 or
            p not in RESIDUES or t.shape != (h, h) or not np.allclose(t, t.conj().T)):
        raise ValueError("Need a Hermitian pair or a projected pentagon")
    spins = h // homes
    fluxes = 1 if homes == 2 else ORDER
    size = 2**(2*h) * fluxes
    idx = np.arange(size)
    word, f = divmod(idx, fluxes)
    bits = (word[:, None] >> np.arange(2*h)) & 1
    number = bits.sum(axis=1)
    occupancy = bits.reshape(size, 2, homes, spins).sum(axis=(1, 3))
    charge = p*(occupancy-spins)
    charge[:, 0] += p*(h-number)
    fields = (f[:, None] - np.cumsum(charge, axis=1)) % ORDER
    if fluxes == 1:
        fields = fields[:, :-1]
    eye = np.diag(np.broadcast_to(mass, (homes,)).repeat(spins))
    b = np.block([[t, eye], [eye, -t]])
    diagonal = bits @ b.diagonal().real + gauge.kappa*prices()[fields].sum(axis=1)
    rows, cols, data = [idx], [idx], [diagonal]
    if fluxes > 1:
        diagonal += gauge.beta
        for sign in (-1, 1):
            rows.append(word*fluxes + (f+sign) % ORDER)
            cols.append(idx)
            data.append(np.full(size, -gauge.beta/2))
    for i, j in zip(*np.nonzero(b), strict=True):
        if i == j:
            continue
        x, y = (j % h)//spins, (i % h)//spins
        move = np.zeros(fields.shape[1], dtype=int)
        if x != y:
            if (x+1) % homes == y and x < len(move):
                move[x] = p
            elif (y+1) % homes == x and y < len(move):
                move[y] = -p
            else:
                raise ValueError("Hop outside the cycle")
        src = idx[(bits[:, i] == 0) & (bits[:, j] == 1)]
        dest = (word[src] ^ (1 << i) ^ (1 << j))*fluxes + (f[src]+move[-1]) % fluxes
        if np.any((fields[dest] - fields[src] - move) % ORDER):
            raise ArithmeticError("Hop violates the specified flux shift")
        between = bits[src, min(i, j)+1:max(i, j)].sum(axis=1)
        rows.append(dest)
        cols.append(src)
        data.append(b[i, j]*(1 - 2*(between % 2)))
    generator = coo_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
                           shape=(size, size)).tocsr()
    return Physical(generator, number, fields, occupancy, fluxes)
