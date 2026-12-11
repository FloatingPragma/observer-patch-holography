"""Two local charge-transfer lines against a common weak stock on a parked root."""

from fractions import Fraction as F
from itertools import product
import json
from math import acos, asin, cos, hypot, log, pi, sin, sqrt

import numpy as np

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from . import screening

# Order within a fixture: root, A near and far, B near and far, then the
# three colours of A and the three of B. Edges point away from the root.
FIXTURES = (
    (3569, 3571, 3568, 3580, 3574, 3544, 3412, 3444, 3583, 3582, 3570),
    (3702, 3708, 3711, 3669, 3671, 3709, 3706, 3685, 3677, 3679, 3678),
)
TREE = ((0, 1), (1, 2), (2, 5), (5, 6), (6, 7),
        (0, 3), (3, 4), (3, 8), (8, 9), (9, 10))
# Full enrollment controls. Root, near, far, neutral leaf, outside colours.
PENDANTS = (
    (232, 235, 234, (), (148, 244, 180, 151, 212, 168)),
    (681, 726, 732, (727,), (686, 683, 674, 687, 680, 682)),
)
U, L = 4, 5
R = (U, U, L, L, U)
I = (L, U, L, U, U)
S = (U, L, L, U, U)
SWITCHES = {"positive": (R, (5,)), "negative": (I, (0,)), "pair": (R, (5, 0))}
WORDS = tuple(w for w in product((U, L), repeat=5) if w.count(L) == 2)
GAINS = (1., .5)
SHOTS = 65536
DELAYS = np.r_[1, 3 * 2**np.arange(17)]


def check(valid, message):
    if not valid:
        raise ValueError(message)


def archive():
    """Verify native reciprocal service, including both coins and rejected signs."""
    n, edges, _ = screening.enrolled(4)
    runs = json.loads((screening.RUNS / "manifest.json").read_bytes())["runs"]
    run = next(r for r in runs if r["level"] == 4)
    check((n, len(edges), run["seed"]) == (5120, 6789, 2026120113), "level or preparation")
    with np.load(screening.RUNS / run["archive"], allow_pickle=False) as data:
        peers, reverse = data["neighbors"], data["reverse"]
        rows, electric = data["primary_rows"], data["electric"]
    launches = []
    pairs = [p for f in FIXTURES for p in (f[1:3], f[3:5])] + [p[1:3] for p in PENDANTS]
    for x, y in pairs:
        k = np.flatnonzero(peers[x] == y).item()
        t = int(reverse[x, k])
        check(reverse[y, t] == k and rows[x, 4+k] >> 4 == rows[y, 4+t] >> 4 == 1,
              "unverified strict pair")
        a, b = map(int, rows[[x, y], 0])
        current = int(electric[x, k])
        charges = tuple(map(int, electric[[x, y], 6]))
        check({a, b} == {0, 2} and current == -int(electric[y, t]), "signed currents")
        outputs = repair_terms(3*a, 3*b)
        check(len(outputs) == 4, "incomplete strict write")
        for coin in (0, 1):
            branches = [z for z in outputs if z.collar == (coin, a-b)]
            check({(t.left, t.right, t.flux, F(t.amplitude)) for t in branches} ==
                  {(U, L, 3*a//2, F(1, 2)), (L, U, -3*b//2, -F(1, 2))},
                  "strict coefficients or orientation")
        match = [z for z in outputs if z.flux == current
                 and (CHARGE_THIRDS[z.left], CHARGE_THIRDS[z.right]) == charges]
        check(sum(z.amplitude**2 for z in match) == F(1, 2), "unresolved herald")
        launches.append((x, y, a, b, current, match[0].left, match[0].right))
    check(all(p[-2:] == (U, L) for p in launches[:4]), "different initial order")
    return edges, launches


def aperture(edges):
    """Keep the entire exterior and test every incidence of each attachment."""
    seats = {v for f in FIXTURES for v in f[1:]}
    tree = {tuple(sorted((f[i], f[j]))) for f in FIXTURES for i, j in TREE}
    check(len(seats) == 20 and len(tree) == 20 and tree <= set(edges), "missing bridge")
    keep = [e for e in edges if seats.isdisjoint(e) or e in tree]
    check(len(edges) - len(keep) == 11, "changed aperture")
    for root, x, y, leaves, colours in PENDANTS:
        incident = {tuple(sorted(e)) for e in edges if not {x, y, *leaves}.isdisjoint(e)}
        check(incident == {tuple(sorted((x, j))) for j in (root, y, *leaves)},
              "full-enrollment pendant")
        network = screening.FlowMinimum(root, edges)
        check(all(c in network.index for c in colours), "unreachable compensator")
    return keep


def controls(edges, kept):
    """Polarize the longitudinal field work using integer primal and dual bounds."""
    root, target = (f[0] for f in FIXTURES)
    path = screening.FlowMinimum(root, kept)
    j = path.index[target]
    hops = 0
    while j:
        j = path.parent[j]
        hops += 1
    scale = 4 * screening.SCALE**2
    extra = [F(x, scale) for x in path.bracket(target)]
    # Change LL|UU to UU|LL at either fixture on the original field wiring.
    lo = hi = 0
    signed = [tuple(zip(f[1:5], (-1, -1, 1, 1), strict=True)) for f in FIXTURES]
    for x, i in signed[0]:
        flow = screening.FlowMinimum(x, edges)
        for y, j in signed[1]:
            a, b = flow.bracket(y)
            if i == j:
                lo, hi = lo-b, hi-a
            else:
                lo, hi = lo+a, hi+b
    check(hops == 22 and 0 < extra[0] <= extra[1] and lo <= hi < 0, "field control")
    return dict(hops=hops, split_charge=extra, full_interaction=[F(lo, scale), F(hi, scale)])


def flux(word):
    """Solve each bridge from its descendant readings. Return in thirds."""
    charges = [CHARGE_THIRDS[w] for w in word + (1, 2, 3, 1, 2, 3)]
    result = []
    for i, j in reversed(TREE):
        result.append(-charges[j])
        charges[i] += charges[j]
    return tuple(reversed(result))


def swap(word, edge):
    i, j = TREE[edge]
    initial = flux(word)
    t = swap_term(word[i], word[j], initial[edge])
    out = list(word)
    out[i], out[j] = t.left, t.right
    changed = list(initial)
    changed[edge] = t.flux
    check(tuple(changed) == flux(tuple(out)), "current leaked outside the booking")
    return tuple(out)


def conjugate(word):
    """Involution of the two branches. The root is a boundary condition."""
    r, a, b, d, e = word
    return (r, 9-d, 9-e, 9-a, 9-b)


def check_symmetry():
    for tail in product((U, L), repeat=4):
        word = (U, *tail)
        dual = conjugate(word)
        check(conjugate(dual) == word, "non-involutive contact map")
        for a, b in ((0, 5), (5, 0)):
            v = flux(word)[a:a+5]
            check(flux(dual)[b:b+5] == (-v[0], -v[1], *v[2:]), "conjugate bridge")
            check(swap(dual, b+1) == conjugate(swap(word, a+1)), "dressed exchange")
    check(swap(R, 5) == I and swap(I, 0) == S, "root loading")
    check(all(conjugate(w) == w for w in (R, S)), "charged comparison")
    check(all(swap(S, i) == S for i in (1, 6)), "unheld pair")


def local_meter(gain):
    """Read the near/far and odd/even instruments on separate copies."""
    g = hypot(gain, .25)
    odd, high = (1-gain/g)/2, (1-.25/g)/2
    cost = high/4 + gain*odd
    return dict(ground_weight=1-high, high=high, odd=odd, reference=14/36+cost, charged=23/36,
                threshold=.25-cost, reversed_threshold=.5-cost,
                exterior_colours_negative=1-cost, exterior_colours_positive=-.25-cost)


def ordered_meter(gain):
    """Eigenangles when each exchange pulse precedes a full free step."""
    angle = acos(cos(1/24)*cos(gain/6))
    weight = (1+sin(1/24)*cos(gain/6)/sin(angle))/2
    return dict(ground_weight=weight, angle=angle, threshold=1/8-gain/2+3*angle)


def apparatus(gain, *, ordered=False, root_offset=0., uniform_offset=0., linear=0.):
    """Fixed two-lower sector including the finite supplier on the root."""
    electric = np.array([sum(v*v for v in flux(w))/36 for w in WORDS])
    electric += np.array([linear*(flux(w)[0]+flux(w)[5]) for w in WORDS])
    free = np.diag(electric + np.array(
        [root_offset*(w[0] == L) + uniform_offset*w.count(L) for w in WORDS]))
    h = free.copy()
    pulse = np.diag(np.exp(-1j*np.diag(free)/3)) if ordered else None
    gates = {}
    for edge in (0, 1, 5, 6):
        order = [WORDS.index(swap(w, edge)) for w in WORDS]
        gates[edge] = np.eye(len(WORDS))[:, order]
        if edge in (1, 6):
            odd = (np.eye(len(WORDS))-gates[edge])/2
            h += gain*odd
            if ordered:
                pulse = pulse @ (np.eye(len(WORDS)) + (np.exp(-1j*gain/3)-1)*odd)
    return h, gates, np.exp(-1j*electric/3), pulse


def fringe(device, name, records):
    """Control-qubit overlap, with both loading and return phases present."""
    h, gates, step, pulse = device
    word, schedule = SWITCHES[name]
    basis = np.eye(len(WORDS))[WORDS.index(word)]
    if pulse is None:
        values, states = np.linalg.eigh(h)
        free = np.exp(-1j*np.outer(records, values)/3)
    else:
        powers = np.stack([np.linalg.matrix_power(pulse, int(n)) for n in records])

    def branch(lit):
        ket = basis
        for edge in schedule:
            ket = step * (gates[edge] @ ket if lit else ket)
        end = (free * (states.T @ ket)) @ states.T if pulse is None else powers @ ket
        for edge in reversed(schedule):
            end = step * (end @ gates[edge].T if lit else end)
        return end

    return np.sum(branch(True).conj() * branch(False), axis=1)


def decode(contrast):
    """Use idle and one-record comparisons before the dyadic sequence."""
    check(contrast.shape == (1+len(DELAYS),), "incomplete comparison")
    if abs(contrast[0]) < .97:
        return None
    lo, hi = -7., 7.
    for n, z in zip(DELAYS, contrast[1:], strict=True):
        if not np.isfinite(z) or abs(z) < .21:
            return None
        t = n/3
        start = np.angle(z * contrast[0].conj())
        theta = start + 2*pi*round(((lo+hi)*t/2-start)/(2*pi))
        lo, hi = max(lo, (theta-.75)/t), min(hi, (theta+.75)/t)
        if lo > hi:
            return None
    return float(lo), float(hi)


def read(device, name, rng):
    z = fringe(device, name, np.r_[0, DELAYS])
    counts = rng.binomial(SHOTS, (1+np.array([z.real, z.imag]))/2)
    x, y = 2*counts/SHOTS - 1
    return dict(counts=counts.T.tolist(), idle_angle=float(np.angle(x[0]+1j*y[0])),
                interval=decode(x+1j*y))


def paired_return(device):
    """The pair uses both switches with the root restored before the dwell."""
    records = [0, 1, 3, 7, 24]
    pair = fringe(device, "pair", records)
    combined = fringe(device, "positive", records) * fringe(device, "negative", records)
    np.testing.assert_allclose(pair[0], np.exp(1j/3), atol=1e-12, rtol=0)
    np.testing.assert_allclose(pair/pair[0], combined/combined[0], atol=1e-12, rtol=0)
    return dict(records=records, x=pair.real.tolist(), y=pair.imag.tolist())


def report():
    edges, launches = archive()
    kept = aperture(edges)
    check_symmetry()
    field = controls(edges, kept)
    rng = np.random.default_rng(2026120113)
    # Two placements, signs, gains, timing choices and quadratures.
    size = 8*len(FIXTURES)*len(GAINS)*(len(DELAYS)+1)
    error = sqrt(4*log(2*size/.01)/SHOTS)
    check(asin((.38+error)/.62)+asin(error) < .75 and .24-error > .21, "detector power")
    panels = []
    for ordered, gain in product((False, True), GAINS):
        meter = ordered_meter(gain) if ordered else local_meter(gain)
        device = apparatus(gain, ordered=ordered)
        check(meter["ground_weight"] >= .62, "weak leading line")
        for fixture in FIXTURES:
            singles = {name: read(device, name, rng) for name in ("positive", "negative")}
            for record in singles.values():
                bounds = record["interval"]
                check(bounds and bounds[0] <= meter["threshold"] <= bounds[1],
                      "missed the independently computed meter value")
            panels.append(dict(root=fixture[0], gain=gain, ordered=ordered, meter=meter, signs=singles,
                               pair=paired_return(device)))
    return dict(launches=launches, shutters=sorted(set(edges)-set(kept)),
                controls=field, records=[0, *DELAYS.tolist()], panels=panels)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, default=str))
