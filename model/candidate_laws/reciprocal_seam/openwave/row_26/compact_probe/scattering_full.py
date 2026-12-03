"""Reopen all registered gateways and survey the same exterior launch cell on the full graphs."""

import argparse
import json
from math import exp, lgamma, log, sqrt

import numpy as np
from scipy.special import jv

from ...receipts import matches
from .scattering import (ARMS, HERE, INPUTS, SHOTS, center_basis, pair_index, sector,
                         survey, tomography)
from .source import fixtures, require


CUTS = (0, 2, 4, 6, 12, 24)
ACQUIRED = (0, 12, 24)
FAMILY = 6*len(ACQUIRED)*6*3
RADIUS = sqrt(log(2*FAMILY/.01)/(2*SHOTS)) + 3e-12


def coefficients(time, half_width):
    """Truncate the uniform Bessel expansion once the norm tail bound falls below 1e-14."""
    z = half_width*time
    if not z:
        return np.ones(1)
    first = int(z)+1
    while True:
        # |J_k(z)| <= (z/2)^k/k! from its integral over [-1,1].
        first_omitted = exp(first*log(z/2)-lgamma(first+1))
        if 2*first_omitted/(1-z/(2*(first+1))) < 1e-14:
            break
        first += 1
    orders = np.arange(first)
    weights = 2*(-1j)**orders*jv(orders, z)
    weights[0] /= 2
    return weights


def propagations(h, start, half_width, times):
    """Propagate exp[-it(H-half_width I)] on all input columns simultaneously."""
    centered = h.copy()
    centered.setdiag(centered.diagonal()-half_width)
    centered.data /= half_width
    # Row-sum bound from the exchange Laplacian: 0 <= H <= 2*half_width I.
    absolute_row_sum = np.asarray(abs(centered).sum(axis=1)).ravel()
    require(np.max(absolute_row_sum) <= 1+1e-14, "Exchange spectrum exceeds the Chebyshev interval")
    series = [coefficients(t, half_width) for t in times]
    sums = [c[0]*start.astype(complex) for c in series]
    previous, term = start, centered @ start
    for degree in range(1, max(map(len, series))):
        for i, weights in enumerate(series):
            if degree < len(weights):
                sums[i] += weights[degree]*term
        previous, term = term, 2*(centered @ term)-previous
    gram = start.T.conj() @ start
    require(all(np.max(abs(ket.T.conj() @ ket - gram)) < 1e-10 for ket in sums),
            "Full-graph evolution changed the source inner products")
    return sums


def panel(fixture):
    n = 12*len(fixture.cells)
    entry = fixture.cuts[0][1]
    h, words = sector(n, fixture.edges, 2)
    start = np.zeros((len(words), 3))
    start[pair_index(n, np.arange(12), entry), :2] = center_basis(fixture)
    remote = 12*fixture.outside + np.arange(12)
    start[pair_index(n, remote, entry), 2] = np.asarray(fixture.columns[fixture.outside])/2
    require(np.max(abs(start.T @ (h @ start) - 6*np.eye(3))) < 1e-12,
            "The complete preparations differ in mean launch energy")
    kets = propagations(h, start, 6, CUTS)
    one, _ = sector(n, fixture.edges, 1)
    local = np.zeros((n, 1))
    local[entry] = 1
    probe_alone = propagations(one, local, 3, CUTS)
    observed = (words//12 == entry//12).sum(axis=1)
    ext = np.arange(n)//12 == entry//12
    records, overlaps = [], []
    for t, ket, probe in zip(CUTS, kets, probe_alone, strict=True):
        if t in (2, 4, 6):
            returns = np.sum(start[:, (0, 2)]*ket[:, (0, 2)], axis=0)
            overlaps.append({"exposure": t,
                             "center_then_outside": [[round(float(z.real), 10)+0.,
                                                      round(float(z.imag), 10)+0.] for z in returns]})
        if t not in ACQUIRED:
            continue
        effects = [ket[observed == k].conj().T @ ket[observed == k] for k in range(3)]
        preds = {name: np.array([(v.conj() @ e[:2, :2] @ v).real for e in effects])
                 for name, v in zip(ARMS[:4], INPUTS, strict=True)}
        preds["outside"] = np.array([e[2, 2].real for e in effects])
        preds["probe_alone"] = np.array([np.sum(abs(probe[~ext])**2), np.sum(abs(probe[ext])**2), 0.])
        prefix = f"oph/full-compact-scatter/1/{fixture.board}/{fixture.footprint}/{t}"
        counts = {name: survey(p, prefix+"/"+name) for name, p in preds.items()}
        for name, p in preds.items():
            require(sum(counts[name]) == SHOTS and np.max(abs(np.array(counts[name])/SHOTS-p)) <= RADIUS,
                    "Full-graph occupation counts reject the exchange response")
        values = np.linalg.eigvalsh(effects[0][:2, :2])
        records.append({"exposure": t, "counts": counts, "vacuum_eigenvalues": (values.round(8)+0.).tolist(),
                        "outside_vacuum": round(float(preds["outside"][0]), 8),
                        "probe_alone_vacuum": round(float(preds["probe_alone"][0]), 8),
                        **tomography(counts, values, RADIUS, "outside"),
                        **tomography(counts, values, RADIUS, "probe_alone")})
    return {"board": fixture.board, "footprint": fixture.footprint, "launch": list(fixture.address(entry)),
            "two_stock_words": len(words), "active_edges": len(fixture.edges),
            "matched_phase_returns": overlaps, "records": records}


def result():
    return {"shots_per_meter": SHOTS, "simultaneous_99_percent_bins": FAMILY,
            "exterior_outcomes": ["zero", "one", "two"], "fixtures": [panel(f) for f in fixtures()]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    measured = result()
    if args.verify:
        require(matches(HERE/"scattering-full.json", measured), "Different full-radius two-stock receipt")
        print("Verified the exterior number meter on all six complete radius-five exchange graphs")
    else:
        print(json.dumps(measured, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
