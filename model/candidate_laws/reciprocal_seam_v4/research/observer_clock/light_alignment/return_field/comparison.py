"""Compare static reference choices and the price of transverse writes."""

import json
from math import ceil, log

import numpy as np
from scipy.sparse import diags, eye
from scipy.sparse.linalg import eigsh

from ..blank import spectrum
from ..joined import motion, probe, records, sector, threshold
from ..joint_price import bath
from ..mobile import purchases
from . import localization, reference


LOW, HIGH = .185, .218
PAD = reference.TICKS//5000
CUT = .040
MARGIN = .00008
ANGLE = .00006


def diagonal(values):
    return diags(np.repeat(values, 2).astype(float))


def vacuum_trial(block, shift):
    """Eigensolver proposes a purchase column. Only its direct bill is used."""
    _, vectors = eigsh(block, k=1, sigma=shift, v0=np.ones(block.shape[0]), tol=1e-10)
    trial = vectors[:, 0]/np.linalg.norm(vectors[:, 0])
    weights = np.sum(abs(trial.reshape(-1, 2))**2, axis=1)
    return trial, weights, float(np.vdot(trial, block @ trial).real)


def square(matrix, cut, tail=0., margin=MARGIN):
    residual = spectrum.factor_error(matrix-(cut+margin)*eye(matrix.shape[0]))
    if not residual+tail < margin:
        raise ValueError("Check square, credit and tail allowance")
    return residual


def control(data, n, lower, on_tree, trial):
    """Keep the spin, voltage, charge labels and all hops, cancel transverse shifts."""
    a, b = data.edges.T
    links = threshold.blocks(b, a, data.turns, n)
    degrees = np.bincount(data.edges.ravel(), minlength=n)
    lap = bath.G*(diagonal(degrees)-links-links.conj().T)
    baseline = square(lap, .0272, margin=.000015)
    _, _, simple = vacuum_trial(lap, .025)
    _, _, raised = vacuum_trial(lap+diagonal(threshold.RAISE*on_tree), .025)
    error = square(lap+diagonal(lower), .17)
    mean = float(np.vdot(trial, lap @ trial).real)
    signs = records.vacuum_signs(trial, data, np.zeros((len(a), 1)))
    if abs(mean-records.hopping(signs)) > 1e-11:
        raise ValueError("Check the control transport")
    return dict(flat_static_floor=.0272-ANGLE, flat_static_ceiling=simple+ANGLE+3e-12,
                raised_ceiling=raised+ANGLE+3e-12, flat_error=baseline,
                field_floor=.17-ANGLE, field_error=error, hopping=mean, signs=signs)


def travel(live, edges, alpha, envelopes):
    """Include all parks, references and the optional seven increments."""
    i, j = edges.T
    scale = reference.TICKS
    price = max(int(max(hi)) for _, hi in envelopes.values())+PAD
    jump = max(int(max(np.max(hi[i]-lo[j]), np.max(hi[j]-lo[i])))
               for lo, hi in envelopes.values())+2*PAD
    if price/scale+threshold.RAISE >= bath.G:
        raise ValueError("Check the range of held payments")
    spread = (jump/scale+threshold.RAISE)/bath.G
    radius = float(np.max(np.einsum("ij,ij->i", alpha, alpha)))
    base = reference.BASE+price/scale+threshold.RAISE
    return dict(spread=spread, base=base, **motion.arrival(live, radius, base, spread))


def sampling(theta, groups, width, tolerance=.003):
    """Include the address score and compare with separate register readings."""
    budget = records.sampling(theta, records.settings(theta), groups, tolerance,
                              credit=HIGH, static=width)
    register = ceil(HIGH**2*log(400)/(2*tolerance**2))
    return dict(**budget, address_max=width, register_copies=register)


def estimates(live, data, theta, alpha, envelopes):
    n = len(live)
    sites = sorted(live)
    selected = threshold.tree(live)
    on_tree = np.array([x in selected for x in sites])
    nominal = (envelopes["observers"][0]+envelopes["observers"][1])/(2*reference.TICKS)
    floor = np.minimum.reduce([lo for lo, _ in envelopes.values()])-PAD
    scalar = localization.ground(live, floor)/reference.TICKS
    if not scalar >= .147 or not 3*bath.G*8e-9/data.smallest <= ANGLE:
        raise ValueError("Check scalar comparison and angular calibration")
    ceiling = localization.leakage(live, floor, selected, 218*reference.TICKS//1000)
    # On excited rows the scalar comparison leaves N in full. At total
    # excess .147+CUT its inverse is bounded by the independent N-CUT.
    block, penalty, tail = threshold.reduced(theta, alpha, data.edges, data.turns, n, [], CUT)
    error = square(block+diagonal(floor/reference.TICKS)-penalty, .147+CUT, tail)
    minimum = .147+CUT-ANGLE
    trial, prob, _ = vacuum_trial(block+diagonal(nominal), .17)
    signs = records.vacuum_signs(trial, data, alpha)
    hopping = records.hopping(signs)
    if abs(hopping-np.vdot(trial, block @ trial).real) > 1e-11:
        raise ValueError("Hopping test disagrees with vacuum block")
    tests = control(data, n, floor/reference.TICKS, on_tree, trial)
    flight = travel(live, data.edges, alpha, envelopes)
    copies = sampling(theta, len(signs), flight["base"]-reference.BASE)
    rows = {}
    raised = float(threshold.RAISE*np.sum(prob[on_tree]))
    for name, (lo, hi) in envelopes.items():
        static = float(prob @ ((lo+hi)/(2*reference.TICKS)))
        high = (hi+PAD)/reference.TICKS
        upper = hopping+float(prob @ high)+ANGLE
        cancelled = tests["hopping"]+float(prob @ high)+ANGLE
        if not (minimum < upper <= upper+raised < HIGH and
                tests["field_floor"] < cancelled < LOW < minimum):
            raise ValueError("Unresolved charge comparison")
        hit = (HIGH-upper-raised)/(HIGH-minimum)
        rows[name] = dict(static=static, upper=upper, charged_hit=(HIGH-upper)/(HIGH-minimum),
                          raised_hit=hit, joint_flight=hit**2*flight["neighbour"],
                          control_upper=cancelled,
                          control_hit=(LOW-cancelled)/(LOW-tests["field_floor"]),
                          transverse_floor=minimum-cancelled,
                          transverse_ceiling=upper-tests["field_floor"])
    return dict(scalar=scalar, lower=minimum, tail=tail, residual=error, tree_ceiling=ceiling,
                trial_peak=sites[np.argmax(prob)], trial_participation=1/float(prob @ prob),
                tree=sorted(selected), trial_tree=float(prob[on_tree].sum()),
                hopping=hopping, signs=signs, flight=flight, sampling=copies,
                control=tests, rows=rows)


def prepare():
    """Keep the per-park witnesses for independent motion measurements."""
    chart, d, curl, graph, parks = purchases.survey()
    live = graph.copy()
    live.remove_nodes_from(parks)
    sector.prepare(live)
    data = sector.links(chart, live)
    env, readings, variation, per_park = reference.compare(chart, d, curl, graph, live, parks)
    if (max(r["maximum"] for r in readings.values()) > .646 or
            variation*2.6+2e-7 > PAD/reference.TICKS):
        raise ValueError("Check the volume reference uncertainty")
    theta, full = spectrum.axes(chart)
    alpha = full[data.index]
    del full
    result = estimates(live, data, theta, alpha, env)
    run = dict(manifest_sha256=bath.source.waves.step.PIN, parks=parks,
               reference=readings, variation=variation, result=result,
               labels_after_arrival=probe.experiment(live))
    return run, live, data, env, per_park


def experiment():
    return prepare()[0]


if __name__ == "__main__":
    print(json.dumps(experiment(), indent=2, allow_nan=False))
