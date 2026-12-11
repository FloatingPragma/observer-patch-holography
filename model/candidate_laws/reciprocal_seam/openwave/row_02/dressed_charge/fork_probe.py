"""Weak transfer on a charged one-stock odd mode of the Level 4 paired leaves."""

from collections import deque
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import permutations
import json

import numpy as np

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from . import fork

HUB, A, B = 726, 727, 732
ROUTE = (726, 681, 683, 680, 724, 756, 744, 747, 746, 749, 741, 743, 740, 552,
         564, 567, 566, 572, 575, 574, 569, 522, 525, 527, 524, 513, 515, 512, 256, 0)
SUPPORT = (1, 2, 3)
OWNERS = (HUB, A, B, *ROUTE[1:])
# Local indices 0,1,2 are the center and its two terminal leaves.
EDGES = ((0, 1), (0, 2), (0, 3), *zip(range(3, len(OWNERS)-1), range(4, len(OWNERS))))
OUT = tuple(range(2, len(EDGES)))
IN = OUT[::-1]
U, L = 4, 5
SIGNS = (1, -1)


def enrollment():
    w, forks = fork.source()
    if (HUB, A, B) not in forks or len(set(OWNERS+SUPPORT)) != len(OWNERS)+3:
        raise ValueError("The charged birth and the custody route must be disjoint from the supports")
    peers = w["peers"]

    def neighbors(x):
        return set(peers[x][w["enrolled"][x]])

    if any(OWNERS[j] not in neighbors(OWNERS[i]) for i, j in EDGES):
        raise ValueError("An exchange uses an unenrolled seam")
    if neighbors(A) != {HUB} or neighbors(B) != {HUB}:
        raise ValueError("Each branch must be a bridge")
    seen, queue = {HUB}, [HUB]
    while queue:
        for x in neighbors(queue.pop())-seen:
            seen.add(x)
            queue.append(x)
    if not seen.issuperset(SUPPORT):
        raise ValueError("The three colour returns must balance this component")
    return w


@dataclass(frozen=True)
class Path:
    """Transport relative to a lower at the hub and fixed colours at 1,2,3."""
    stocks: tuple
    writes: tuple
    exterior: tuple = ()  # per-step impulses outside the two bridges, including waits
    leaf_steps: int = 0

    def check(self):
        # The full reference has divergence -3 here and +1 at each fixed support.
        charge = [-3]+[0]*(len(OWNERS)-1)
        for (i, j), x in zip(EDGES, self.writes, strict=True):
            charge[i] += x
            charge[j] -= x
        if tuple(charge) != tuple(CHARGE_THIRDS[s] for s in self.stocks):
            raise ValueError("The sharp word violates the electric cuts")

    def book(self, edge=None, strict=None):
        stocks, writes = list(self.stocks), list(self.writes)
        exterior = None
        if edge is not None:
            i, j = EDGES[edge]
            t = strict if strict is not None else swap_term(stocks[i], stocks[j])
            stocks[i], stocks[j] = t.left, t.right
            writes[edge] += t.flux
            if edge >= 2 and t.flux:
                exterior = (edge, t.flux)
        # A terminal bridge lies on no face. Its squared field contributes
        # 9/36 for one lower, for a relative phase of -1/12 per step.
        a, b = writes[:2]
        if (a, b) not in ((0, 0), (3, 0), (0, 3)):
            raise ValueError("Unexpected bridge flux")
        p = Path(tuple(stocks), tuple(writes), self.exterior+(exterior,),
                 self.leaf_steps+(a*a+b*b)//9)
        p.check()
        return p


def birth(coin=0, balance=True):
    """Condition on a collar. Path coefficients below have a common 1/sqrt(2)."""
    source = Path((0, 0, 6)+(0,)*(len(OWNERS)-3), (0, 3)+(0,)*len(OUT))
    source.check()
    terms = [t for t in repair_terms(0, 6) if t.collar == (coin, -2)]
    if {t.left for t in terms} != {U, L} or len(terms) != 2:
        raise ValueError("Expected the two coherent weak alternatives")
    paths = []
    for t in terms:
        p = source.book(1, t)
        p = p.book(1 if balance else None).book(0)
        paths.append((2*F(t.amplitude), p))
    return paths


def apply(paths, schedule):
    for edge in schedule:
        paths = [(a, p.book(edge)) for a, p in paths]
    return paths


def select(paths, sign, hub):
    """Uniform selector preparation, one full swap, then a signed projection."""
    out = []
    for a, p in paths:
        for i in range(2):
            q = p.book(i)
            if q.stocks[0] == hub:
                out.append((a*F(sign**i, 2), q))
    return out


def overlap(left, right):
    value = 0j
    for a, p in left:
        for b, q in right:
            if p.exterior != q.exterior:
                raise ValueError("Unequal exterior c4 histories need a field overlap")
            if p.stocks == q.stocks:
                if p.writes != q.writes:
                    raise ValueError("Equal matter with different sharp transport")
                value += float(a*b/2)*np.exp(1j*(p.leaf_steps-q.leaf_steps)/12)
    return value


def weight(paths):
    return float(overlap(paths, paths).real)


def parity(paths):
    """Matched no-swap and transposition arms with one empty center."""
    stay = apply(paths, (0, 0, 1, 1))
    swap = apply(paths, (0, 1, 0, None))
    return float((1-overlap(stay, swap).real/weight(paths))/2)


def dwell(paths, steps, gain=1):
    """The free gate on this occupied sector, discarding only its common phase."""
    if steps < 0 or gain < 0 or not np.isclose(parity(paths), 1, atol=1e-13, rtol=0):
        raise ValueError("Only a verified odd mode may use the compact free evolution")
    singleton, = {s for _, p in paths for s in p.stocks[1:3] if s}
    if singleton not in (U, L) or any(
            p.stocks[0] or any(p.stocks[3:-1]) or p.stocks[-1] != U+L-singleton
            or sorted(p.stocks[1:3]) != [0, singleton] for _, p in paths):
        raise ValueError("An active spectator or a missing custody record changes the release")
    # Both terms leaving the leaves must reach the same complete hub word.
    heads = [(a, p.book(0 if p.stocks[1] else 1)) for a, p in paths]
    if abs(weight(heads)) > 1e-13:
        raise ValueError("The two outgoing contacts did not cancel")
    energy = gain/2 + (singleton == L)/4
    return apply(paths, (None,)*steps), energy


def transfer(parked, steps):
    """Read both selector signs and every possible center result on the same input."""
    free, energy = dwell(parked, steps)
    supplied = apply(free, IN)
    donor = supplied[0][1].stocks[0]
    accepted, panel = None, []
    for sign in SIGNS:
        for center in (0, U+L-donor):
            selected = select(supplied, sign, center)
            row = dict(sign=sign, center=center, probability=weight(selected)/weight(parked))
            if center:
                home = apply(selected, OUT)
                row["odd"] = parity(home)
                if sign == 1:
                    accepted = home
            panel.append(row)
    return accepted, dict(donor=donor, free_energy_over_common=energy, outcomes=panel)


def coherent(paths, waits, recorded=False):
    """Keep the U/L reservoir coherent until the two control arms recombine."""
    norm, inner = 0., 0j
    loaded = [select(paths, 1, x) for x in (U, L)]
    for group in loaded if recorded else [loaded[0]+loaded[1]]:
        held = apply(group, (None,)*waits)
        reference = [(a/2, p.book()) for a, p in held]
        probe = select(held, 1, U)+select(held, 1, L)
        norm += (weight(reference)+weight(probe))/2
        inner += overlap(reference, probe)
    return dict(accepted=norm, minus=float((1-inner.real/norm)/2))


def spin_control(wiring):
    """A phase on one occupied leaf can fake a returned order sign."""
    centers = [triple[0] for triple in fork.EXPECTED]
    distances = []
    for root in centers:
        seen, queue = {root: 0}, deque([root])
        while queue:
            i = queue.popleft()
            for j in wiring["peers"][i, wiring["enrolled"][i]]:
                if j not in seen:
                    seen[j] = seen[i]+1
                    queue.append(j)
        distances.append([seen[j] for j in centers])
    d = np.array(distances)
    symmetries = [s for s in permutations(range(len(centers)))
                  if np.array_equal(d, d[np.ix_(s, s)])]
    x = np.array([[0, 1], [1, 0]])
    a = np.diag([1, -1])
    b = 1j*x@a
    odd = np.array([1., -1.])/np.sqrt(2)
    order = (a@b-b@a)/2
    return dict(centers=centers, enrolled_distances=distances, center_permutations=symmetries,
                single_loss=[float(1-abs(odd@v@odd)**2) for v in (a, b)],
                returned_minus=float(abs(odd@order@odd)**2))


def copy_control(parked):
    """Compress each orbital into a neutral selector, exchange selectors and restore."""
    compression = np.zeros((2, 2))
    center = []
    for _, p in parked:
        j = 0 if p.stocks[1] else 1
        for i in range(2):
            q = p.book(i)
            if q.stocks[0] == L:
                center.append(q)
                compression[i, j] = 1/np.sqrt(2)
                if q.book(i).stocks != p.stocks or q.book(i).writes != p.writes:
                    raise ValueError("Decompression failed")
    if len(set(center)) != 1:
        raise ValueError("The selector preserved a second copy of the input")
    np.testing.assert_allclose(compression.T @ compression, np.eye(2)/2, atol=1e-14)
    pair = np.kron(compression, compression)
    idle = pair.T @ pair
    swap = pair.T @ np.eye(4)[[0, 2, 1, 3]] @ pair
    odd, even = np.array([[1., -1.], [1., 1.]])/np.sqrt(2)
    inputs = [np.kron(odd, odd), np.kron(odd, even)]
    inputs.extend((inputs[1]+s*np.kron(even, odd))/np.sqrt(2) for s in SIGNS)
    success = np.linalg.norm(idle@inputs[0])**2
    np.testing.assert_allclose(swap.T@swap, success*np.eye(4), atol=1e-14)
    return dict(success=float(success), minus=[
        float(np.linalg.norm((idle-swap)@v)**2/(4*success)) for v in inputs])


def run():
    w = enrollment()
    paths = birth()
    loader, probes = [], []
    copies = copy_control(apply(select(paths, 1, U), OUT))
    for center in (U, L):
        for sign in SIGNS:
            selected = select(paths, sign, center)
            parked = apply(selected, OUT)
            loader.append(dict(sign=sign, custody=center, probability=weight(parked),
                               odd=parity(parked)))
            if sign == 1 and center == U:
                for n in (0, 7, 31):
                    neutral, up = transfer(parked, n)
                    returned, down = transfer(neutral, n)
                    probes.append(dict(steps=n, up=up, down=down,
                                       joint=weight(returned)/weight(parked),
                                       returned_odd=parity(returned)))
    return dict(level=w["level"], seed=w["seed"], journal_sha256=fork.JOURNAL_SHA,
                fork=[HUB, A, B], custody=ROUTE, supports=SUPPORT, loader=loader,
                coherent=[dict(waits=n, **coherent(paths, n)) for n in (0, 18, 37)],
                center_recorded=coherent(paths, 0, True), probes=probes,
                spin_control=spin_control(w), logical_exchange=copies)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
