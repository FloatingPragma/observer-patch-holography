"""An electric comparison of a transferred lower with the untransferred word."""

from itertools import pairwise, product
from math import pi

import networkx as nx
import numpy as np
from scipy.linalg import expm

from .....reciprocal_seam.electric import CHARGE_THIRDS, repair_terms, swap_term
from ....dynamics import PHASE_DENOMINATOR, RATE, _layers
from ....research.free_records.box import cli
from ...rest_reference import step
from ...row_30 import waves
from . import formation_meter as meter

PATH = (2004, 2036, 2024, 1940, 1943, 1941, 1949, 1951,
        1950, 1938, 4129, 4131, 4130, 4142, 4137, 4139)
MIDDLE = 7
EDGES = tuple(pairwise(PATH))
SETTINGS = ((-1, -1), (0, -1), (-2, -1), (-3, -1), (-1, -2))
BLANK = (5,)*8+(0,)*8
ARRIVAL = 16
DONOR = 1948


def preparation(f, bridge, neutral=0):
    """The original word and all words reachable after one central comparison."""
    half = tuple(f if j % 2 == 0 else -3-f for j in range(7))
    base = half+(bridge,)+half
    if neutral not in (0, 4):
        raise ValueError("A vacancy or an upper is required")
    start = (5,)*8+(neutral,)*8
    words, fields = [start], [base]
    for i, j in product(range(8), repeat=2):
        a, b = MIDDLE-i, MIDDLE+1+j
        words.append(start[:a]+(neutral,)+start[a+1:b]+(5,)+start[b+1:])
        fields.append(tuple(e+3*(a <= k < b) for k, e in enumerate(base)))
    return words, fields


def exterior(links, base, *, labels=BLANK):
    """Route the fixed compensation without using a guide edge."""
    outside = nx.Graph(sorted(links))
    outside.remove_edges_from(EDGES)
    tree = list(nx.bfs_edges(outside, PATH[0], sort_neighbors=sorted))
    sites = [b for _, b in tree if b not in PATH][:24]
    held = [[i, 1+j % 3] for j, i in enumerate(sites)]
    demand = dict.fromkeys(outside, 0)
    demand.update({i: CHARGE_THIRDS[z] for i, z in held})
    demand.update({i: CHARGE_THIRDS[z] for i, z in zip(PATH, labels, strict=True)})
    for (a, b), e in zip(EDGES, base, strict=True):
        demand[a] -= e
        demand[b] += e
    routed = []
    for a, b in reversed(tree):
        if demand[b]:
            routed.append([b, a, demand[b]])
            demand[a] += demand[b]
            demand[b] = 0
    assert len(held) == 24 and not any(demand.values())
    return dict(held=held, fixed=routed)


def supply(links, balance):
    """Retain the two collars and both charge outcomes of a strict source."""
    home = PATH[MIDDLE]
    assert links[home, DONOR] == links[DONOR, home] == 21
    assert DONOR not in {a for a, _ in balance["held"]}
    # The sparse exterior omits zero writes and stores just one orientation.
    target = sum(e if a == home else -e for a, b, e in balance["fixed"]
                 if {a, b} == {home, DONOR})
    fields = []
    for t in repair_terms(0, 6, target+3):
        a, b, e = t.left, t.right, t.flux
        if a == 4:
            turn = swap_term(a, b, e)
            a, b, e = turn.left, turn.right, turn.flux
        assert (a, b, e) == (5, 4, target)
        fields.append([t.collar[0], t.left, t.flux, float(t.amplitude**2)])
    assert sum(row[-1] for row in fields) == 1
    return dict(incoming=target+3, reports=fields, final=target)


def visits(links):
    order = sorted((i for i in range(len(EDGES)) if i != MIDDLE),
                   key=lambda j: links[EDGES[j]])
    layers = [[order[j] for j in layer] for layer in _layers([EDGES[j] for j in order])]
    assert [sorted(group) for group in layers] == [list(range(0, 15, 2)), [1, 3, 5, 9, 11, 13]]
    return layers


def flight(f, bridge, layers, rate=RATE, extra=0., neutral=0):
    """Joint generator on 65 words. The central exchange acts only at launch."""
    words, fields = preparation(f, bridge, neutral)
    ix = {w: i for i, w in enumerate(words)}
    prices = np.sum(np.square(fields), axis=1)/PHASE_DENOMINATOR
    # Subtract only a common phase, including any cost per conserved stock.
    energy = np.diag(prices-prices[0]+extra)
    cut = MIDDLE
    seam = swap_term(5, neutral, bridge)
    assert (seam.left, seam.right, seam.flux) == (neutral, 5, bridge+3)
    source = np.zeros(len(words), complex)
    contact = energy[:2, :2]+RATE*np.array([[1., -1.], [-1., 1.]])
    source[:2] = expm(-1j*contact)[:, 0]
    turns = {}
    for k in range(len(EDGES)):
        if k == cut:
            continue
        swaps = []
        for word, field in zip(words, fields, strict=True):
            term = swap_term(word[k], word[k+1], field[k])
            j = ix[word[:k]+(term.left, term.right)+word[k+2:]]
            assert fields[j] == field[:k]+(term.flux,)+field[k+1:]
            swaps.append(j)
        turns[k] = rate*(np.eye(len(words))-np.eye(len(words))[swaps])

    def sweep(left, right):
        u = np.eye(len(words))
        for group in layers:
            h = energy.copy()
            for k in group:
                if (k < cut and left) or (k > cut and right):
                    h += turns[k]
            u = expm(-1j*h) @ u
        return u

    return source, sweep


def terminal(bridge):
    """One more actual central contact after a local phase on the right lower."""
    def contact(e):
        d = ((e+3)**2-e**2)/PHASE_DENOMINATOR
        return expm(-1j*np.array([[RATE, -RATE], [-RATE, RATE+d]]))[1]

    a, b = contact(bridge)
    # A second transfer is possible if both different labels have moved away.
    again = abs(contact(bridge+3)[0])**2

    def right(v, phase=1):
        pair = v[1:].reshape(8, 8)
        other = np.sum(abs(pair[1:, 0])**2)+again*np.sum(abs(pair[1:, 1:])**2)
        return [round(float(other+abs(a*v[0]+z*phase*b*v[1])**2), 10)
                for z in (1, -1, -1j, 1j)]
    return right


def short(source, sweep, right):
    out = []
    v = source
    for _ in range(meter.LAST+1):
        out.append(right(v))
        v = sweep @ v
    return out


def delayed(source, sweep, target, right):
    """Mix the terminal probabilities over the sum of sixteen uniform delays."""
    p = np.ones(1)
    for _ in range(meter.REPEATS):
        p = np.convolve(p, np.ones(meter.WIDTH)/meter.WIDTH)
    v = source
    rates = []
    for n in range(len(p)+meter.LAG):
        rates.append(right(v, np.exp(1j*target*n)))
        v = sweep @ v
    return [np.tensordot(p, rates[i:i+len(p)], 1).round(10).tolist()
            for i in (0, meter.LAG)]


def delivery(f, bridge, layers, source, both):
    """Compare the far-end charge and the far-end load before a terminal contact."""
    reports = []
    for neutral in (0, 4):
        if neutral:
            source, sweep = flight(f, bridge, layers, neutral=neutral)
            both = sweep(1, 1)
        v = np.linalg.matrix_power(both, ARRIVAL) @ source
        words, _ = preparation(f, bridge, neutral)
        probs = abs(v)**2
        reports.append(dict(neutral=neutral,
                            charged=round(float(probs @ [w[-1] == 5 for w in words]), 10),
                            occupied=round(float(probs @ [w[-1] != 0 for w in words]), 10)))
    return reports


def mobile(source, one, right):
    """Full swaps on the right before and after the two free contacts."""
    def route(v, site):
        # The donor side waits, so the sole missing lower is next to the join.
        assert np.linalg.norm(v[9:]) < 1e-13
        w = v.copy()
        w[[1, site+1]] = w[[site+1, 1]]
        return w

    return [right(route(one @ route(source, i), j))
            for i, j in ((2, 2), (3, 3), (2, 4), (3, 1))]


def read(mounted=False):
    links = waves.wiring(mounted)
    layers = visits(links)
    rows = []
    for f, b in SETTINGS:
        balance = exterior(links, preparation(f, b)[1][0])
        strict = supply(links, balance)
        source, sweep = flight(f, b, layers)
        right = terminal(b)
        calibration = [short(source, sweep(*pair), right) for pair in ((0, 0), (1, 0), (0, 1))]
        prediction = meter.predict(*calibration)
        interior = mobile(source, sweep(0, 1), right)
        both = sweep(1, 1)
        joint = delayed(source, both, prediction["target"], right)
        _, altered = flight(f, b, layers, RATE/2)
        rows.append(dict(field=f, bridge=b, balance=balance, strict=strict,
                         launch_transfer=round(float(abs(source[1])**2), 10),
                         idle_left_right=calibration, prediction=prediction, both=joint,
                         joint_reading=meter.resolve(joint, calibration[0][0], prediction),
                         half_exchange=right(altered(1, 1) @ source),
                         registered=right(both @ source), interior=interior,
                         moving=meter.interior(interior, calibration[0][1]),
                         far_end=delivery(f, b, layers, source, both)))
    return dict(release=step.s.RELEASE, level=4, seed=step.s.SEED, manifest_sha256=step.PIN,
                archive_sha256=step.DIGEST, holders=list(PATH),
                priorities=[links[e] for e in EDGES], visits=layers, counts_per_sweep=2,
                resolution=meter.ERROR, width=meter.WIDTH, repeats=meter.REPEATS,
                lag=meter.LAG, delivery_sweeps=ARRIVAL, donor=DONOR, panels=rows,
                electron_rest_energy=None)


if __name__ == "__main__":
    cli(read, __file__)
