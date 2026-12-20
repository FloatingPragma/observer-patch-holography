"""One excitation and three possible extra electric readings per edge."""

import numpy as np

from ..unison import versions
from ..unison_loom import connection as field
from ..unison_spindle import law as spindle

# A single mobile excitation. The source setting is part of the opening.
CHARGE = {"minus": -1, "plus": 1, "neutral": 0, "erased": -1, "idle": -1}


def trigger(codes):
    return versions.load_changes(codes) & (codes[..., -1] // 3 % 3 == 1)


def shift(key, k, delta, limit=1):
    """Update an edge of the sparse flux tuple. None denotes a blocked crossing."""
    if delta == 0:
        return key
    flux = dict(key)
    new = flux.get(k, 0) + delta
    if abs(new) > limit:
        return None
    if new:
        flux[k] = new
    else:
        del flux[k]
    return tuple(sorted(flux.items()))


def phase(M, q):
    """Character of the doublet, triplet or complete volume line."""
    if q < 0:
        M = M[..., 3:, 3:]
    if q > 0:
        M = M[..., :3, :3]
    z = np.linalg.det(M)
    if not np.isfinite(z).all() or np.max(abs(abs(z) - 1)) > 1.0e-8:
        raise ArithmeticError("nonunitary")
    return z / abs(z)


class Induction:
    """Sparse exact occupation basis. Position -1 is the empty sector.
    A deposit at i uses position -2-i and remains in the link constraint.
    Each outstanding central flux is -1, 0 or 1. No branch cutoff.
    """

    law = "unison_induction"
    charges = CHARGE
    moving_hold = False
    limit = 1
    carry_columns = 0
    committed = ()

    def __init__(self, opening, settings, rng, arm, edges):
        if (
            not np.isin(settings, [0, 1]).all()
            or np.any((opening == 1) & (settings == 1))
            or settings.sum() > 1
        ):
            raise ValueError("bad source")
        self.origin = int(settings.argmax()) if settings.any() else -1
        self.psi = {(self.origin, ()): 1.0 + 0j}
        self.rng = rng
        self.arm = arm
        self.q = self.charges[arm]
        self.edges = edges
        self.step = phase(spindle.STEP, self.q)

    def verify(self):
        """Check the local divergence constraint on every branch, including deposits."""
        if not abs(sum(abs(v) ** 2 for v in self.psi.values()) - 1) < 1.0e-8:
            raise ArithmeticError("lost norm")
        for h, key in self.psi:
            if self.origin != -1 and h == -1:
                raise ValueError("lost source")
            if self.origin == -1:
                if h != -1 or key:
                    raise ValueError("empty sector")
                continue
            end = h if h >= 0 else -2 - h
            debt = {}

            def change(i, d):
                debt[i] = debt.get(i, 0) + d

            change(self.origin, self.q)
            change(end, -self.q)
            for e, value in self.committed:
                a, b = self.edges[e]
                change(a, value)
                change(b, -value)
            for e, j in key:
                if not 1 <= abs(j) <= self.limit:
                    raise ValueError("flux")
                a, b = self.edges[e]
                change(a, j)
                change(b, -j)
            if any(debt.values()):
                raise ValueError("regional balance")

    def index(self, weights):
        c = np.cumsum(weights)
        if not len(c) or not np.isfinite(c[-1]) or c[-1] <= 0:
            raise ValueError("empty measurement")
        target = min(c[-1] * self.rng.random(), np.nextafter(c[-1], 0))
        return int(np.searchsorted(c, target, side="right"))

    def meter(self, base, noise, precision):
        """One joint diagonal instrument. The auxiliary mixture draw
        generates the pointer only. All complex amplitudes persist.
        """
        states = sorted(self.psi)
        chosen = states[self.index([abs(self.psi[x]) ** 2 for x in states])]
        noise = noise / np.sqrt(precision)
        for k, m in chosen[1]:
            noise[..., k] += m
        # The square-root likelihood relative to the zero-flux density.
        c = 1 if noise.ndim == 1 else noise.shape[0]
        u = noise if c == 1 else noise.sum(0)
        score = [precision / 4 * sum(2 * m * u[k] - c * m * m for k, m in key) for _, key in states]
        offset = max(score)
        a = np.array([self.psi[x] for x in states]) * np.exp(np.asarray(score) - offset)
        if not np.linalg.norm(a) > 0:
            raise ArithmeticError("unresolved likelihood")
        a /= np.linalg.norm(a)
        self.psi = dict(zip(states, a, strict=True))
        self.verify()
        return base + noise

    def transfer(self, incoming, outgoing):
        """A single exchange uses just the incoming link. No intermediate hold."""
        return None

    def contact(self, layers, idx, codes, turns, transport, after=None):
        r = phase(turns, self.q)
        u = phase(transport, self.q)
        cross = self.transfer(u, after)
        # Each batch has disjoint endpoints. Each basis state can meet
        # at most one contact in a batch.
        for ids, ii, jj, ll, _ in layers:
            sites = {}
            for n, i, j, slot in zip(ids, ii, jj, ll, strict=True):
                k = int(idx[n])
                c = int(codes[i, slot])
                a, b, new = c // 27, c // 9 % 3, c // 3 % 3
                strict = abs(a - b) == 2
                move = bool((a + b) % 2 and a != new)
                split = a == b != 1
                for h, other, side, value in ((i, j, 1, a), (j, i, -1, b)):
                    local = r[k] if side == 1 else r[k].conjugate()
                    if (
                        (not move or self.moving_hold)
                        and value != 1
                        and not strict
                        and self.arm != "idle"
                    ):
                        local *= self.step
                    sites[h] = (other, k, side, local, move, split)
            out = {}

            def add(state, v):
                out[state] = out.get(state, 0j) + v

            for state in sorted(self.psi):
                h, key = state
                v = self.psi[state]
                if h not in sites:
                    add(state, v)
                    continue
                other, k, side, local, move, split = sites[h]
                v *= local
                nxt = shift(key, k, -side * self.q, self.limit) if move or split else None
                if nxt is None:
                    # At a flux boundary the missing two-state block is
                    # a singleton. The carrier stays even on load transfer.
                    add(state, v)
                    continue
                if move and cross is not None:
                    # Every nonzero link has j^2 = 1. Only this link changes.
                    change = len(nxt) - len(key)
                    stay, pass_on = cross(k, side, v, self.psi[state], sites[other][3], change)
                    add(state, stay)
                    add((other, nxt), pass_on)
                    continue
                if split:
                    add(state, v / np.sqrt(2.0))
                    v *= 1j / np.sqrt(2.0)
                add((other, nxt), v * (u[k] if side == 1 else u[k].conjugate()))
            self.psi = out
        self.verify()

    def close(self, codes):
        # The diagonal free turn of the flux register commutes with the
        # electric read. Each nonzero entry contributes j^2 = 1.
        for state, v in self.psi.items():
            self.psi[state] = v * np.exp(0.5j * field.H * len(state[1]))
        # The control measures the whole occupation basis before capture.
        if self.arm == "erased":
            states = sorted(self.psi)
            x = states[self.index([abs(self.psi[s]) ** 2 for s in states])]
            self.psi = {x: 1.0 + 0j}
        ask = trigger(codes)
        ans = -ask.astype("i1")
        # Keep coherence inside each local detector outcome.
        groups = {}
        for state in sorted(self.psi):
            h, _ = state
            v = self.psi[state]
            who = h if h >= 0 and ask[h] else -1
            if h >= 0 and codes[h, -1] // 3 % 3 == 1 and who == -1:
                raise ValueError("neutral leak")
            groups.setdefault(who, {})[state] = v
        names = sorted(groups)
        weights = [sum(abs(v) ** 2 for v in groups[x].values()) for x in names]
        k = self.index(weights)
        h = names[k]
        if h >= 0:
            ans[h] = 1
        self.psi = {
            (-2 - h if h >= 0 else i, key): v / np.sqrt(weights[k]) for (i, key), v in groups[h].items()
        }
        self.verify()
        return ans
