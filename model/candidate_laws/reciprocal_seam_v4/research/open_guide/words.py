"""Direct stock replay on the binary occupations. No fitted inputs or band reduction."""

from math import sqrt

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh, expm_multiply

from ...dynamics import PHASE_DENOMINATOR, RATE
from . import lane, wires


class Book:
    """One word for each choice of occupied seats. The fields follow on the tree."""

    def __init__(self, size, added, offers=1):
        if not (0 <= added <= offers) or offers not in (1, 2) or (offers == 2 and size != 2):
            raise ValueError("The two offers require the short guide")
        self.added, self.offers = added, offers
        self.contacts = 2*size-1
        self.number = 2*(size-1)+added
        self.words = np.array([i for i in range(1 << (2*self.contacts))
                               if i.bit_count() == self.number])
        self.labels = np.full(1 << (2*self.contacts), -1)
        self.labels[self.words] = np.arange(len(self.words))
        self.occupied = (self.words[:, None] >> np.arange(2*self.contacts)) & 1
        self.indices = self.occupied.nonzero()[1].reshape(-1, self.number)

    def generator(self, f, *, twist=True, graded=True, flags=True, short=None, connected=True):
        """Price the two local readings and sum every allowed home, tip and bridge swap."""
        row = np.arange(len(self.words))
        energy = np.zeros(len(row))
        entries = [(row, row, energy)]
        size = (self.contacts+1)//2
        cap = wires.capacities(size, self.offers)
        if short is not None:
            cap[short] -= 1
        spine, _, loc = wires.records(self, self.added, f)
        if np.any(cap < spine**2):
            raise ValueError("Unfunded field")
        enabled = cap > spine**2

        def hop(i, j, coefficient):
            use = self.occupied[:, i] != self.occupied[:, j]
            target = self.labels[self.words[use] ^ (1 << i) ^ (1 << j)]
            values = np.broadcast_to(coefficient, row.shape)[use]
            if j-i == 2:
                segment = slice(loc[i//2]+1, loc[j//2]+1)
                ready = np.all(enabled[:, segment], axis=1)
                values = values*(ready[use] & ready[target] & connected)
            entries.append((row[use], target, values))

        for j in range(self.contacts):
            home, tip = self.occupied[:, 2*j:2*j+2].T
            bias = -3-f if j % 2 else f
            energy += ((bias+3*tip)**2-bias**2)/PHASE_DENOMINATOR
            energy += RATE*(home != tip)
            marked = (home+tip == (0 if j % 2 else 2))
            energy += 2*RATE*(int(flags)*marked-j % 2)
            hop(2*j, 2*j+1, -RATE)
            if j:
                for r in range(2):
                    i = 2*j-2+r
                    sign = 1-2*int(graded)*self.occupied[:, i+1]
                    hop(i, i+2, RATE*(-1)**(j-1+int(twist)*r)*sign)
        a, b, values = (np.concatenate(x) for x in zip(*entries))
        return coo_matrix((values, (a, b)), shape=(len(row), len(row))).tocsr()

    def prepare(self, p):
        """Expand the actual ramp, including leakage, by all occupied minors."""
        _, basis = np.linalg.eigh(p)
        return np.linalg.det(basis[:, -self.number:][self.indices])


def mean(h, x):
    return float(np.vdot(x, h @ x).real)


def replay(size, f, stops, steps, **changes):
    """Offer the paid lower, record the two refusals and propagate all accepted words."""
    blank, loaded = Book(size, 0), Book(size, 1)
    h0 = blank.generator(f, **changes)
    h1 = loaded.generator(f, **changes)
    p, activation = lane.rise(size, f, steps)
    x = blank.prepare(p)
    before = mean(h0, x)
    if abs(np.linalg.norm(x)-1) > 1e-8:
        raise ValueError("Unnormalized preparation")
    ground = {}
    if not changes:
        seed = (blank.occupied == (np.arange(p.shape[0])//2 % 2)).all(axis=1)
        e, v = eigsh(h0, k=1, which="SA", v0=seed.astype(float))
        deviation = float(np.linalg.norm(x-v[:, 0]*np.vdot(v[:, 0], x)))
        ground = dict(energy=float(e[0]), residual=float(np.linalg.norm(h0 @ v-v*e)),
                      deviation=deviation)
        if max(deviation, ground["residual"], activation["leakage"]) > 1e-6:
            raise ValueError("Ramp outside the forecast allowance")
    free = blank.occupied[:, 0] == 0
    if changes.get("short") == 0:
        raise ValueError("The donor transfer has no reserved headroom")
    refused = x.copy()
    refused[free] = 0.
    y = np.zeros(len(loaded.words), complex)
    y[loaded.labels[blank.words[free]+1]] = x[free]
    z = float(np.vdot(y, y).real)
    y /= sqrt(z)
    work = mean(h1, y)-before
    refusal = mean(h0, refused)-(1-z)*before
    source = lane.strict()["accepted"]
    chance = source*z
    stats = dict(activation=activation, reference=ground, before=before, work=work,
                 weighted_refusal=refusal, offered=source, admitted=chance,
                 wrong=1-source, occupied=source*(1-z))
    rows = []
    previous = 0
    for t in stops:
        if t != previous:
            y = expm_multiply((-1j*(t-previous))*h1, y)
        if abs(np.linalg.norm(y)-1) > 1e-9 or abs(mean(h1, y)-before-work) > 1e-8:
            raise ValueError("Release changed the norm or mean energy")
        hit = np.clip(chance*(abs(y)**2 @ loaded.occupied), 0., chance)
        rows.append(dict(field=f, count=t, admitted=chance, hit=hit.tolist(),
                         miss=(chance-hit).tolist()))
        previous = t
    return stats, rows
