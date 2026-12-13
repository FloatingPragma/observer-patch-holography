"""Two-stock passage through the five enrolled gateway pairs around A and B."""
import argparse
from fractions import Fraction as F
from functools import cache
from itertools import permutations
import json
from math import log, pi, sqrt
from struct import Struct

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix

from . import gateway_pair as gp, open_recoil as o, orbital_balance as ob, orbital_current as cur

# (central address, local port, other address, remote port). AB first.
GATES = ((o.A, 8, o.B, 10), (o.A, 0, o.H, 3), (o.B, 3, o.C, 0),
         (o.A, 2, 1553752996, 1), (o.B, 1, 1553752666, 2))
PAIR = np.array(list(permutations(range(28), 2)))
INDEX = np.full((28, 28), -1, dtype=int)
INDEX[tuple(PAIR.T)] = np.arange(len(PAIR))
CENTRE = tuple((x+12*j, y+12*j) for j in (0, 1) for x, y in cur.EDGES)
BRIDGES = ((8, 22), (0, 24), (15, 25), (2, 26), (13, 27))
CUT = np.isin(PAIR[:, 0], [*range(12), 24, 26])
N = 2**42
RADIUS = sqrt(log(8192/.01)/(2*N))+1e-8


def verified_owners(fetch):
    """Authenticate block 1486 once and return the checked owner reader."""
    src = gp.src
    src.checked(fetch(gp.DATA+"manifest.json"), src.MANIFEST)
    meta = json.loads(src.checked(fetch(gp.LDC+"observer-directory/index.json"), src.INDEX))
    block = meta["block"]
    records = {}
    for f, pattern in (("core-mask.u8", "B"), ("keys.u64", "<Q"), ("neighbors.u32", "<3I"),
                       ("ports.u8", "3B"), ("reverse.u8", "3B"), ("rows.u8", "48B"),
                       ("electric.i8", "8b")):
        fmt = Struct(pattern)
        n = block*fmt.size
        buf = fetch(gp.DATA+"material/"+f, n*src.BLOCK, n)
        records[f] = fmt, src.checked(buf, meta["blocks"][f][src.BLOCK])

    def get(row):
        group, index = divmod(row, block)
        src.require(group == src.BLOCK, "Outside block")
        values = [s.unpack_from(b, s.size*index) for s, b in records.values()]
        core, (address,), peers, ports, reverse, word, e = values
        src.require(core == (1,) and word[47] == 1, "Uncertified owner")
        return address, peers, ports, reverse, word, e

    src.geometry(get)
    return get


def verify_source(fetch, extra=()):
    """Check both ends directly against the hashed Level 202 blocks."""
    src = gp.src
    get = verified_owners(fetch)
    for start, i, end, j in GATES+extra:
        row = {o.A: src.A, o.B: src.B, o.H: src.H}[start]
        addr, peers, ports, reverse, word, _ = get(row)
        s = ports.index(i)
        t = reverse[s]
        other, back, remote, slots, w, _ = get(peers[s])
        src.require((addr, other, remote[t], back[t], slots[t]) == (start, end, j, row, s)
                    and (word[7] >> s) & (w[7] >> t) & 1, "Changed contact")


def field(matched):
    sites, edges, base, _ = o.layout()
    profile = [F(n, 28) for n in base]
    if matched:
        # Circulate -3/2 thirds around the second hexagon. Charge sums stay fixed.
        face = (o.A, o.B, o.C, o.X, o.Y, 1553752996, o.A)
        for start, end in zip(face, face[1:]):
            x, y = sites.index(start), sites.index(end)
            profile[edges.index(tuple(sorted((x, y))))] -= F(3, 2)*(1 if x < y else -1)
    return profile


def prices(matched=False):
    """One sharp field history per terminal position on this tree."""
    sites, edges, _, _ = o.layout()
    profile = field(matched)
    costs = []
    for left, _, right, _ in GATES:
        x, y = sites.index(left), sites.index(right)
        e = profile[edges.index(tuple(sorted((x, y))))]*(1 if x < y else -1)
        costs.append(((e+3)**2-e**2)/36)
    ab, ah, bc, az, by = costs
    return (F(0),)*12+(ab,)*12+(ah, ab+bc, az, ab+by)


def swap(x, y):
    p = np.arange(28)
    p[x], p[y] = y, x
    return INDEX[tuple(p[PAIR].T)]


def generator(bridges=5, matched=False, gain=1):
    if not 1 <= bridges <= 5 or gain not in (1, .5):
        raise ValueError("Check contacts and exposure")
    rows, cols = [], []
    for edge in CENTRE+BRIDGES[:bridges]:
        target = swap(*edge)
        i = np.flatnonzero(target != np.arange(len(PAIR)))
        rows.extend(i)
        cols.extend(target[i])
    h = coo_matrix((-gain*np.ones(len(rows))/2, (rows, cols)), shape=(len(PAIR),)*2).tocsr()
    h.setdiag(np.array(prices(matched), dtype=float)[PAIR[:, 0]]-h.sum(axis=1).A.ravel())
    return h


@cache
def modes(bridges=5, matched=False, gain=1):
    return eigh(generator(bridges, matched, gain).toarray())


def lift(which, word):
    where = INDEX[tuple((np.array(ob.WORDS)+12*which).T)]
    out = np.zeros((len(PAIR), word.shape[1]), dtype=word.dtype)
    out[where] = word
    return out


def doorway(which, sign):
    # Half of a maximally entangled pair of dimension four, with the
    # source reference indexed by columns. The basis at A is immaterial.
    q = np.linalg.qr(ob.reference(10 if which else 8))[0]
    v = cur.line(sign)@ob.insert(10 if which else 8, q)
    return lift(which, v/sqrt((1+sign/sqrt(2))/24))


def fly(t, state, **schedule):
    w, v = modes(**schedule)
    return v@(np.exp(-1j*t*w)[:, None]*(v.T@state))


def both(which):
    return np.hstack([doorway(which, s) for s in (-1, 1)])


def joint(t, marked=False, **schedule):
    src, dst = both(1), both(0)
    end = fly(t, dst, **schedule)
    if marked:
        # Keep a distinguishable copy of both starting positions.
        rows = (end[:, :, None]*src[:, None, :]).reshape(len(PAIR), 64)
        density = rows.T@rows.conj()/8
    else:
        z = (end.T@src).ravel()/sqrt(8)
        density = np.outer(z, z.conj())
    return density


def bases():
    """Reference tomography. Seven matchings, each with a real and imaginary read."""
    order = list(range(8))
    for _ in range(7):
        pairs = list(zip(order[:4], order[4:][::-1], strict=True))
        for phase in (1, 1j):
            yield pairs, phase
        order = order[:1]+order[2:]+order[1:2]


def record(rng, density):
    """Sample complete reference indices and both signs in each paired basis."""
    def sample(probs):
        if min(probs) < -1e-10 or abs(sum(probs)-1) > 1e-10:
            raise ValueError("Invalid reference probabilities")
        rates = np.maximum(0., probs)
        return rng.multinomial(N, rates/rates.sum()).tolist()

    banks = [sample(density.diagonal().real)]
    for pairs, phase in bases():
        basis = np.zeros((8, 8), complex)
        for k, (i, j) in enumerate(pairs):
            basis[2*k:2*k+2, i] = 1
            basis[2*k:2*k+2, j] = [phase, -phase]
        banks.append(sample((basis@density@basis.conj().T).diagonal().real/2))
    return banks


def decode(banks):
    ref = np.diag(np.array(banks[0], complex)/N)
    for (pairs, phase), batch in zip(bases(), banks[1:], strict=True):
        for k, (i, j) in enumerate(pairs):
            ref[i, j] += phase*(batch[2*k]-batch[2*k+1])/(2*N)
            ref[j, i] = ref[i, j].conjugate()
    return ref


def witness(yes, counts):
    least = np.linalg.eigvalsh(decode(counts))[0]
    lower = max(0., least-sqrt(120)*RADIUS)
    clean = max(0., 2*(yes/N-RADIUS)-1)
    return dict(bound=clean**2+lower, least=least)


def certificate(rng, density):
    """Joint swap and reference tomography, with independent banks of arrivals."""
    chance = np.trace(density).real
    if chance < 1e-10:
        raise ValueError("No resolved arrivals")
    state = density/chance
    ref = np.trace(state.reshape(8, 8, 8, 8), axis1=0, axis2=2)
    purity = np.trace(state@state).real
    mismatched = np.sum(state.diagonal().real.reshape(2, 4, 2, 4)[0, :, 1, :])
    mismatched += np.sum(state.diagonal().real.reshape(2, 4, 2, 4)[1, :, 0, :])
    launch = int(rng.binomial(N, chance))
    missed = rng.negative_binomial(N, chance, size=18).tolist()
    yes = int(rng.binomial(N, min(1., (1+purity)/2)))
    changed = int(rng.binomial(N, mismatched))
    counts = record(rng, ref)
    attempts = 19*N+sum(missed)
    rejected = int(rng.negative_binomial(attempts, (1-1/sqrt(2))/48))
    return dict(arrivals=launch, failures=missed, swap=yes, reference=counts,
                source_rejections=rejected, launches=attempts, changed=changed,
                chance=launch/N, mismatch=changed/N, **witness(yes, counts))


def odd(state, edge):
    return float(np.linalg.norm(state-state[swap(*edge)])**2/16)


def energy(state):
    return np.linalg.norm(state, axis=1)**2 @ np.array(prices(), float)[PAIR[:, 0]]/4


def push(rng, t, sign):
    """Symmetric impulse work at the AB cut with every output included."""
    initial = doorway(1, sign)
    state = fly(t, initial)
    open_cost = sum(odd(initial, e) for e in BRIDGES)
    close_cost = sum(odd(state, e) for e in BRIDGES)
    bins = []
    for angle in (0, pi/3, -pi/3):
        impulsed = np.exp(1j*angle*CUT[:, None])*state
        bins.append(int(rng.binomial(N, odd(impulsed, BRIDGES[0]))))
    work = ((bins[1]+bins[2])/2-bins[0])/N
    return dict(counts=bins, work=work, electric_change=energy(state)-energy(initial),
                activation=open_cost, recovered=close_cost)


def run():
    rng = np.random.default_rng(gp.route.LEAD+15)
    result = {}
    for t in (1024, 1938, 1939, 1940):
        result[t] = dict(arrival=certificate(rng, joint(t)),
                         work=[push(rng, t/2, s) for s in (-1, 1)])
    result["controls"] = {name: certificate(rng, joint(1939, **opts)) for name, opts in (
        ("marked", dict(marked=True)), ("two", dict(bridges=3)), ("matched", dict(matched=True)),
        ("half", dict(gain=.5)))}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-public", action="store_true")
    if parser.parse_args().verify_public:
        verify_source(gp.fetch_public)
    print(json.dumps(run(), indent=2))
