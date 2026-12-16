"""Euclidean dilution test using opposed first frequencies and unknown end gains."""

from itertools import combinations, permutations, product

import numpy as np
from flint import arb, arb_mat, ctx

from .. import decode, leaves


def interval(measured):
    """Invert the Bernstein bound with variance bounded by the trial mean."""
    h = (arb(2)/arb("1e-9")).log()/leaves.TRIALS
    pad = arb("2e-11")
    a = arb(float(measured))
    b = 2*h/3 + pad
    root = ((2*h).sqrt()+(2*h+4*(a+b)).sqrt())/2
    return arb(a, ((2*h).sqrt()*root+b).upper())


def matrix(rates):
    """A symmetric reciprocal strength. No ordinals, routing or calibration supplied."""
    names = sorted({x for edge in rates for x in edge})
    if len(names) < 3 or set(rates) != set(permutations(names, 2)):
        raise ValueError("Missing or repeated address")
    entries = []
    for i in names:
        row = []
        for j in names:
            if i == j:
                row.append(arb(0))
                continue
            p, q = (interval(rates[pair]) for pair in ((i, j), (j, i)))
            if not (p > 0 and q > 0 and 0 < rates[i, j] <= 1):
                raise ValueError("Unresolved receiver")
            row.append(1/(p*q).sqrt())
        entries.append(row)
    return arb_mat(entries)


def positive(gram):
    """Positive pivots prove positive definiteness by symmetric elimination."""
    for k in range(gram.nrows()):
        if not gram[k, k] > 0:
            return False
        for i in range(k+1, gram.nrows()):
            factor = gram[i, k]/gram[k, k]
            for j in range(i, gram.nrows()):
                gram[j, i] = gram[i, j] = gram[i, j]-factor*gram[k, j]
    return True


def certified(entries, ids, vectors, sign):
    """Check all orthants of the original coordinates, up to simultaneous reversal."""
    basis = arb_mat(vectors.tolist())
    for tail in product((-1, 1), repeat=len(ids)-1):
        choice = dict(zip(ids, (1,)+tail, strict=True))
        def worst(i, j):
            x = sign*entries[i][j]
            return x.lower() if choice[i] == choice[j] else x.upper()

        vertex = arb_mat([[worst(i, j) for j in ids] for i in ids])
        if not positive(basis.transpose()*vertex*basis):
            return False
    return True


def witnessed(rows, sign):
    """Look for a signed subspace in the full matrix or a principal restriction."""
    entries = rows.tolist()
    mid = np.array([[float(e.mid()) for e in row] for row in entries])
    n = len(mid)
    for q in range(n-1, 0, -1):
        for size in range(n, q, -1):
            for ids in combinations(range(n), size):
                values, vectors = np.linalg.eigh(sign*mid[np.ix_(ids, ids)])
                if values[-q] <= 0:
                    continue
                if certified(entries, ids, vectors[:, -q:], sign):
                    return q, ids
    return 0, ()


def infer(rates):
    """A lower bound for inverse-square geometry, including all choices of pivot."""
    with ctx.workprec(160):
        rows = matrix(rates)
        positive, _ = witnessed(rows, 1)
        negative, witness = witnessed(rows, -1)
    if positive > 1:
        raise ValueError("No compatible Euclidean dimension")
    names = sorted({x for edge in rates for x in edge})
    return dict(receivers=len(names), negative=negative, minimum=max(0, negative-1),
                witness=tuple(names[i] for i in witness))


def invert(strength, pivot):
    """Squared ranges up to a common factor after inversion at one receiver."""
    names = sorted({x for pair in strength for x in pair} - {pivot})
    delta = np.zeros((len(names), len(names)))
    for i, j in permutations(range(len(names)), 2):
        a, b = names[i], names[j]
        delta[i, j] = strength[a, pivot]*strength[b, pivot]/strength[a, b]
    return delta


def production(level, tag, field=True):
    """Registered release on a replica of the pinned guide, or the changed field control."""
    guide = leaves.guide(level)
    scans = leaves.scans(guide, tag, field=field)
    if field:
        observed = leaves.measure(level, tag, scans)
        rates = {pair: rate for pair, (_, rate) in observed.items()}
    else:
        rates = {}
        for (i, j), predicted in scans.items():
            rng = np.random.default_rng([2026120113, level, tag, 61, i, j])
            counts = rng.binomial(leaves.TRIALS, predicted)/leaves.TRIALS
            if np.max(abs(counts-predicted)) > leaves.RADIUS:
                raise ArithmeticError("Control frequencies")
            hits = np.flatnonzero(counts > leaves.RADIUS)
            if not len(hits):
                raise ValueError("Unresolved control")
            rates[i, j] = counts[hits[0]]
    # Validate numerical propagation separately. Only frequencies enter infer.
    ordinals = {pair: int(np.argmax(series > leaves.RADIUS))+1
                for pair, series in scans.items()}
    forecast = decode.predict(ordinals, leaves.calibration(tag) if field else .5)
    for pair, series in scans.items():
        k = ordinals[pair]-1
        if np.any(series[:k] > 2e-11) or abs(series[k]-forecast[pair]) > 2e-11:
            raise ArithmeticError("First-path discrepancy")
        if not interval(rates[pair]).contains(float(forecast[pair])):
            raise ArithmeticError("Missed the first arrival")
    return infer(rates)


def targets(dimension):
    """An independently specified comparison with different gains on each side."""
    if dimension not in (2, 3):
        raise ValueError("Choose the plane or the volume control")
    sites = np.array([(0, 0, 0), (2, 0, 0), (0, 2, 0), (2, 3, 1),
                      (3, 1, 3), (1, 1, -1), (-1, 2, 2)])[:, :dimension]
    probabilities = {}
    counts = {}
    for i, j in permutations(range(len(sites)), 2):
        square = sum((sites[i]-sites[j])**2)
        p = (.15+.01*i)*(.25-.015*j)/square
        rng = np.random.default_rng([2026120113, 62, dimension, i, j])
        probabilities[i, j] = p
        counts[i, j] = rng.binomial(leaves.TRIALS, p)/leaves.TRIALS
        if not interval(counts[i, j]).contains(float(p)):
            raise ArithmeticError("Missed the control")
    return sites, probabilities, counts


if __name__ == "__main__":
    for dim in (2, 3):
        print("control", dim, infer(targets(dim)[2]))
    for size in range(1, 5):
        for label in (1, 5):
            for native in (True, False):
                print(size, label, native, production(size, label, native), flush=True)
