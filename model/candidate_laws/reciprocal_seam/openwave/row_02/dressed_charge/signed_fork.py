"""Two independently loaded lowers over a mobile, resolved neutral reference."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations
import json

import numpy as np
from scipy.linalg import expm
import sympy as sp

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from . import fork, fork_probe

SITES = (fork_probe.HUB, fork_probe.A, fork_probe.B, 681)
U, L = fork_probe.U, fork_probe.L
ROUTES = ("AAACBACCCB", "ACCABCAACB")
DONORS = (686, 683)
CHAINS = ((686, 674, 721, 723), (683, 680, 724, 756))
TAIL = (683, 682, 693, 695, 692)
LINKS = ((681, 726), (726, 727), (726, 732), (681, 686), (681, 683)) + tuple(
    e for chain in (*CHAINS, TAIL) for e in zip(chain, chain[1:]))
PAIRS = tuple(combinations(range(4), 2))


def enrollment():
    w, _ = fork.source()
    sites = set(sum(LINKS, ()))
    inside, exits = set(), []
    for i in sorted(sites):
        for j in w["peers"][i, w["enrolled"][i]]:
            if j in sites:
                inside.add(tuple(sorted((i, int(j)))))
            else:
                exits.append((i, int(j)))
    if len(inside) != len(sites)-1 or inside != {tuple(sorted(e)) for e in LINKS}:
        raise ValueError("The sixteen-owner aperture is not the expected tree")
    with np.load(fork.JOURNAL, allow_pickle=False) as journal:
        rows, electric = journal["primary_rows"], journal["electric"]
        for a, b in ((695, 692), (726, 732)):
            slot = int(np.flatnonzero(w["peers"][a] == b).item())
            slots = [slot, int(w["back"][a, slot])]
            np.testing.assert_array_equal(rows[[a, b], :2], [[0, 1], [2, 1]])
            np.testing.assert_array_equal(rows[[a, b], np.array(slots)+4] >> 4, [1, 1])
            target = (-3, 0) if a == 695 else (0, -3)
            np.testing.assert_array_equal(electric[[a, b], 6], target)
            np.testing.assert_array_equal(electric[[a, b], slots], [target[0], -target[0]])
    return exits


def tree(labels):
    charge = {x: CHARGE_THIRDS[y] for x, y in labels.items()}
    fields = {}
    for i, j in reversed(LINKS):
        fields[i, j] = -charge[j]
        charge[i] += charge[j]
    if charge[681] != 0:
        raise ValueError("Uncompensated charged history")
    return fields


def book(labels, edge=None, strict=None):
    """Advance the matter and field. Return the numerator of the c4 phase."""
    fields = tree(labels)
    if edge:
        i, j = edge
        write = strict if strict is not None else swap_term(labels[i], labels[j])
        labels[i], labels[j] = write.left, write.right
        fields[edge] += write.flux
        if fields != tree(labels):
            raise ValueError("Unmatched reciprocal write")
    return sum(x*x for x in fields.values())


def staged(k, site):
    """One U at A or B, k lowers on the star, with the other stocks in custody."""
    labels = dict.fromkeys(sum(LINKS, ()), 0)
    for chain in CHAINS:
        labels.update(zip(chain[1:], (1, 2, 3)))
    labels[692], labels[site] = U, U
    labels[726 if k == 2 else 686] = L
    labels[681 if k else 683] = L
    return labels


def prepare():
    """Use every sharp second-source outcome and retain both local strict alternatives."""
    branches = defaultdict(list)
    weights = Counter()
    for index, remote in enumerate(repair_terms(0, 6)):
        initial = dict.fromkeys(sum(LINKS, ()), 0)
        for chain in CHAINS:
            initial.update(zip(chain[1:], (1, 2, 3)))
        initial[732] = initial[692] = 6
        book(initial, (695, 692), remote)
        book(initial, (695, 692) if initial[695] == U else None)
        for edge in reversed(tuple(zip(TAIL[:-2], TAIL[1:-1]))):
            book(initial, edge)
        for local in repair_terms(0, 6):
            state = initial.copy()
            phase = book(state, (726, 732), local)+book(state, (726, 732))+book(state, (726, 727))
            for choice in (0, 1):
                out = state.copy()
                cost = phase+book(out, (726, SITES[choice+1]))
                for sign in (-1, 1):
                    # The background sign is the negative of the selector sign.
                    amplitude = F(remote.amplitude)*F(local.amplitude)*F((-sign)**choice, 2)
                    weights[sign, out[726]] += amplitude**2
                    if out[726] != L:
                        continue
                    u = 727 if out[727] == U else 732
                    labels, spent = out.copy(), cost
                    for k, schedule in enumerate((((681, 726), (681, 686)),
                                                  ((681, 683),), ((681, 726), (681, 686)))):
                        for edge in schedule:
                            spent += book(labels, edge)
                        if labels != staged(k, u):
                            raise ValueError("The donor did not reach the intended endpoint")
                        branches[index, local.collar, sign, k].append((u, amplitude, spent))
    if len(branches) != 48 or len(weights) != 4 or set(weights.values()) != {F(1, 4)}:
        raise ValueError("Incomplete preparation")
    for (_, _, sign, _), pair in branches.items():
        (a, x, p), (b, y, q) = sorted(pair)
        if (a, b) != (727, 732) or y != sign*x or p != q:
            raise ValueError("The selected sign or its compensating phase changed")
    return {f"{s:+d},hub={h}": str(x) for (s, h), x in weights.items()}


def basis(k):
    if k not in (0, 1, 2):
        raise ValueError("Use the blank, one or two lower stocks")
    return sorted(set(permutations((U,)+(L,)*k+(0,)*(3-k))))


def initial(k, sign):
    words = basis(k)
    x = np.zeros(len(words), int)
    for site, weight in ((727, 1), (732, sign)):
        labels = staged(k, site)
        x[words.index(tuple(labels[i] for i in SITES))] = weight
    return x


def columns(k):
    """Read each address and each spoke, including swaps of two neutral labels."""
    words = basis(k)
    swaps = np.zeros((3, len(words), len(words)), int)
    electric = np.zeros(len(words), int)
    for n, word in enumerate(words):
        labels = staged(k, 727)
        labels.update(zip(SITES, word))
        f = tree(labels)
        electric[n] = sum(v*v for v in f.values())-28-9*k
        for i in range(3):
            other = labels.copy()
            book(other, LINKS[i])
            dest = tuple(other[j] for j in SITES)
            swaps[(i+2) % 3, words.index(dest), n] = 1  # reorder C,A,B to A,B,C
    return swaps, electric


def generator(k, gains):
    swaps, electric = columns(k)
    return np.diag(electric/36)+sum(
        j/2*(np.eye(len(s))-s) for j, s in zip(gains, swaps, strict=True))


def embedding(sign):
    """Two charged positions and a signed ordering of U and vacancy elsewhere."""
    words = basis(2)
    w = np.zeros((len(words), len(PAIRS)), int)
    for n, pair in enumerate(PAIRS):
        holes = [i for i in range(4) if i not in pair]
        for site, factor in zip(holes, (1, sign)):
            word = tuple(L if x in pair else U if x == site else 0 for x in range(4))
            w[words.index(word), n] = factor
    return w


def swap_sector(sign):
    w = embedding(sign)
    swaps, _ = columns(2)
    blocks = (w.T @ swaps @ w)//2
    np.testing.assert_array_equal(swaps @ w, w @ blocks)
    np.testing.assert_array_equal(w.T @ w, 2*np.eye(6))
    return blocks


def one_body(gains):
    """Charged exterior-square description on the selected two-lower sector only."""
    a = np.zeros((4, 4))
    a[0, 1:] = a[1:, 0] = gains
    return -(a+np.diag(a.sum(axis=0)))/2+np.diag([0, .25, .25, -.75])


def gauge():
    # Order the charged positions before the neutral ones. Then change sign
    # once for a charge on the hub of the bipartite graph.
    entries = []
    for pair in PAIRS:
        order = pair+tuple(i for i in range(4) if i not in pair)
        inversions = sum(x > y for i, x in enumerate(order) for y in order[i+1:])
        entries.append((-1)**(inversions+(0 in pair)))
    return np.diag(entries)


def collision(gains, exposure):
    h = generator(2, gains)
    w, d = embedding(-1), gauge()
    k = one_body(gains)
    # The normalized antisymmetric two-particle embedding.
    wedge = np.zeros((16, 6))
    for j, (a, b) in enumerate(PAIRS):
        wedge[4*a+b, j], wedge[4*b+a, j] = 1, -1
    lift = wedge.T @ (np.kron(k, np.eye(4))+np.kron(np.eye(4), k)) @ wedge/2
    np.testing.assert_allclose(d @ w.T @ h @ w @ d / 2,
                               lift+(1+sum(gains))*np.eye(6), atol=1e-14)
    unitary = expm(-1j*exposure*h)
    ends = [i for i, x in enumerate(basis(2)) if x[1] == x[2] == L]
    hits = [float(np.linalg.norm(unitary[ends]@initial(2, s))**2/2) for s in (-1, 1)]
    single = expm(-1j*exposure*k)
    determinant = np.linalg.det(single[np.ix_([1, 2], [0, 3])])
    np.testing.assert_allclose(hits[0], abs(determinant)**2, atol=1e-13)
    return dict(gains=gains, exposure=exposure, odd=hits[0], even=hits[1])


def route(word, site):
    """Distinguishing tags are used only to calibrate the two permutations."""
    labels = staged(2, site)
    origin = list(range(4))
    visits, crossings, cost = Counter(), Counter(), 0
    for letter in word:
        i = "HABC".index(letter)
        if (labels[726] == L) == (labels[SITES[i]] == L):
            raise ValueError("This route must move exactly one lower at every booking")
        crossings[letter, labels[726] == L] += 1
        origin[0], origin[i] = origin[i], origin[0]
        cost += book(labels, LINKS[i % 3])
        visits[tuple(j for j, s in enumerate(SITES) if labels[s] == L)] += 1
    return origin, visits, crossings, cost, labels


def fringe():
    for site in (727, 732):
        turned, held = (route(word, site) for word in ROUTES)
        if (turned[0] != [3, 2, 1, 0] or held[0] != list(range(4))
                or turned[1:4] != held[1:4]
                or turned[4] != staged(2, SITES[1]+SITES[2]-site)
                or held[4] != staged(2, site)):
            raise ValueError("History, tag or phase mismatch")
    out = {}
    for sign, name in ((-1, "odd"), (1, "even")):
        swaps = swap_sector(sign)
        amplitudes = []
        for word in ROUTES:
            state = np.eye(6, dtype=int)[:, PAIRS.index((0, 3))]
            for x in word:
                state = swaps["ABC".index(x)]@state
            amplitudes.append(state)
        out[name] = F(1-int(amplitudes[0]@amplitudes[1]), 2)
    return dict(words=ROUTES, phase_numerator=turned[3],
                minus={k: int(x) for k, x in out.items()})


def one_stock():
    """Obstruction to extending the signed transport by one scalar per address."""
    words = basis(1)
    swaps, electric = columns(1)
    center = np.eye(len(words), dtype=int)[:, [i for i, x in enumerate(words) if x[0] == L]]
    exchange = 3*np.eye(len(words), dtype=int)-swaps.sum(axis=0)
    blocks = []
    for move in swaps:
        leaf = move@center
        np.testing.assert_array_equal(center.T@exchange@leaf, -np.eye(3))
        np.testing.assert_array_equal(leaf.T@np.diag(electric)@leaf,
                                      np.eye(3)*np.max(electric@leaf))
        blocks.append(leaf.T@exchange@leaf-np.eye(3, dtype=int))
    a, b = blocks[:2]
    commutator = sp.Matrix(a@b-b@a)
    if commutator.rank() != 2 or commutator*sp.ones(3, 1) != sp.zeros(3, 1):
        raise ValueError("Recheck the common background line")
    return dict(twice_neutral_exchange=[b.tolist() for b in blocks],
                commutator_rank=commutator.rank())


def lines(k, gain):
    """Exact visible polynomial on 4*energy above the colour offset."""
    h = generator(k, [gain]*3)+k*np.eye(len(basis(k)))/4
    m = np.rint(4*h).astype(int)
    np.testing.assert_array_equal(m, 4*h)
    seed = initial(k, -1)
    x, terms = sp.Matrix(seed), []
    for _ in range(len(h)+1):
        terms.append(x)
        null = sp.Matrix.hstack(*terms).nullspace()
        if null:
            break
        x = sp.Matrix(m)*x
    z = sp.Symbol("z")
    poly = sp.Poly.from_list(list(reversed(null[0])), gens=z)
    intervals = poly.intervals(eps=sp.Rational(1, 10**12))
    if len(intervals) != poly.degree() or any(n != 1 for _, n in intervals):
        raise ValueError("Expected distinct real visible roots")
    (lo, hi), _ = intervals[0]
    values, vectors = np.linalg.eigh(h)
    weights = (vectors.T@seed)**2/2
    measured = []
    for (a, b), _ in intervals:
        energy = float((a+b)/8)
        measured.append([energy, float(sum(weights[abs(values-energy) < 1e-10]))])
    np.testing.assert_allclose(sum(r[1] for r in measured), 1., atol=1e-13)
    # The reference parks this word at its measured electric cost.
    parked = F(sum(v*v for v in tree(staged(k, 727)).values())-28, 36)
    step = expm((-1j/3)*(h-float(parked)*np.eye(len(h))))
    state = seed
    flags = []
    for n in range(2*len(h)):
        c = seed@state/2
        expected = sum(w*np.exp(-1j*n*(e-float(parked))/3) for e, w in measured)
        np.testing.assert_allclose(c, expected, rtol=0, atol=1e-12)
        flags.append([float((1+c.real)/2), float((1+c.imag)/2)])
        state = step@state
    return dict(lowers=k, gain=gain, parked=str(parked),
                coefficients=list(map(int, poly.all_coeffs())),
                first_interval=[str(lo/4), str(hi/4)], energy_weight=measured,
                parked_comparison=flags)


def run():
    exits = enrollment()
    return dict(journal_sha256=fork.JOURNAL_SHA, closed_exits=exits,
                channels=prepare(), interference=fringe(), one_stock=one_stock(),
                arrivals=[collision(g, 4) for g in ((1, 1, 1), (.5, .5, .5), (.5, 1, 1))],
                lines=[lines(k, gain) for gain in (1, .5) for k in range(3)])


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
