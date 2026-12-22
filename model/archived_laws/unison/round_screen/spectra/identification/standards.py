"""Calibrate Arc from two real launches, then test two other unforced deliveries."""

import argparse
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import beta, chi2, t

from . import archive, flight, impulse, units
from .response import sides

# One simultaneous calibration, transfer, precision and recoil test per level.
RISK = .05 / 20


def project(pilot, design, response, risk):
    """Enclose coefficients by inverting a projection of the true drift residual."""
    count, dimension = pilot.shape
    if count <= dimension or design.shape != pilot.shape or response.shape != (count,):
        raise ValueError("insufficient matched comparisons")
    if np.linalg.matrix_rank(pilot) < dimension:
        raise ValueError("unresolved pilot")
    basis = np.linalg.qr(pilot, mode="reduced")[0]
    h = basis.T @ design
    z = basis.T @ response
    k = beta.isf(risk, dimension/2, (count-dimension)/2)
    gram = h.T @ h-k*(design.T @ design)
    if np.linalg.eigvalsh(gram)[0] <= 0:
        raise ValueError("unbounded calibration")
    centre = np.linalg.solve(gram, h.T @ z-k*(design.T @ response))
    residual = response-design @ centre
    excess = k*(residual @ residual)-np.sum((basis.T @ residual)**2)
    if excess < 0:
        raise ValueError("empty calibration")
    return centre, np.sqrt(excess*np.linalg.inv(gram).diagonal())


@dataclass(frozen=True)
class Calibration:
    sides: csr_matrix
    error: csr_matrix
    pin: float
    radius: float


def independent_edges(edges, candidates):
    used = set()
    selected = []
    for edge in candidates:
        if not used.intersection(edges[edge]):
            selected.append(edge)
            used.update(edges[edge])
    return np.asarray(selected)


def calibrate(faces, pilot, measured):
    """Use only the first delivery for choosing projections on the second."""
    edges = sides(faces)
    m = len(edges)
    group, labels, x, _ = impulse.labels(faces)
    ways = np.column_stack([labels[:m], labels[m:]])
    classes, memberships = np.unique(np.sort(ways, axis=1), axis=0, return_inverse=True)
    coef = np.empty(1+labels.max())
    delta = np.empty_like(coef)
    error = RISK/(len(classes)+1)
    count = min(len(pilot), len(measured["rate"]))
    start, rate, end, _ = np.moveaxis(measured["rate"][:count], -1, 0)
    pilot = pilot[:count]
    change = measured["close"][:count]-(measured["lo"][:count]+measured["hi"][:count])/2
    pin, radius = project(pilot.reshape(-1, 1), rate.reshape(-1, 1), (end-start).ravel(), error)

    for k, (i, j) in enumerate(classes):
        idx = independent_edges(edges, np.flatnonzero(memberships.ravel() == k))
        sign = np.where(labels[idx] == i, 1, -1)
        p, q = edges[idx].T
        u, v = np.where(sign == 1, p, q), np.where(sign == 1, q, p)

        def design(r):
            b = np.column_stack((r[:, u].ravel(), -r[:, v].ravel()))
            return b.sum(1, keepdims=True) if i == j else b

        c, err = project(design(pilot), design(rate), (change[:, idx]*sign).ravel(), error)
        coef[i], coef[j] = c[0], c[-1]
        delta[i], delta[j] = err[0], err[-1]

    if np.any(coef <= delta) or pin[0] <= radius[0]:
        raise ValueError("unresolved orientation")
    index = (np.tile(np.arange(m), 2), x)
    shape = (m, len(group))
    C = csr_matrix((np.r_[np.ones(m), -np.ones(m)]*coef[labels], index), shape=shape)
    E = csr_matrix((delta[labels], index), shape=shape)
    return Calibration(C, E, float(pin[0]), float(radius[0]))


def readings(fit, stars, pairs, tape, flux):
    """Bound the perturbations in D, f and each drift row throughout the box."""
    result, energy = units.readings(fit.sides, fit.pin, stars, pairs, tape, flux)
    before = np.arange(0, len(flux)-1, 3)
    halo = fit.error[:, stars].T
    d = ((halo @ abs(tape["close"][before]).T).T
         + fit.radius*abs(tape["rate"][before][:, stars, 2]))
    f = (halo @ abs(flux[before+1]).T).T
    drift = fit.error[pairs] @ abs(tape["rate"][2::3, :, 1]).T
    return dict(**result, d2=float(np.sum(d*d)), f2=float(np.sum(f*f))), energy, np.sum(drift**2, axis=1)


def material(totals, ratio):
    size, ff = totals["transfers"], totals["ff"]
    ed, ef = np.sqrt([totals["d2"], totals["f2"]])
    den = np.sqrt(ff)-ef
    if size <= 2 or den <= 0:
        return None
    centre = totals["df"]/ff
    scatter = np.sqrt(max(0., totals["dd"]-centre*totals["df"]))
    error = ed+abs(centre)*ef
    sampling = t.isf(RISK/2, size-2)*np.sqrt(ratio/(size-2))*(scatter+error)/den
    deviation = error/den+ef*scatter/den**2
    return dict(centre=float(centre), sampling=float(sampling), calibration=float(deviation),
                bounds=[float(centre-sampling-deviation), float(centre+sampling+deviation)])


def compare(fit, edges, samples):
    stars, pairs = units.select(edges)
    rows = []
    power = np.zeros(len(pairs))
    uncertainty = np.zeros(len(pairs))
    for tape, flux, source in samples:
        summary, energy, change = readings(fit, stars, pairs, tape, flux)
        rows.append(dict(source=source, **summary))
        power += energy
        uncertainty += change
    totals = {k: sum(row[k] for row in rows) for k in rows[0] if k != "source"}
    precision = chi2.ppf([RISK/2, 1-RISK/2], totals["contrasts"])/totals["power"]

    def metrics(shift):
        h = (abs(fit.sides)+shift*fit.error).power(2)
        diag = np.asarray(h[:, stars].sum(axis=0)).ravel()+(fit.pin+shift*fit.radius)**2
        return diag, np.asarray(h[pairs].sum(axis=1)).ravel()

    low, small = metrics(-1)
    high, large = metrics(1)
    q = material(totals, high.max()/low.min())
    length, spread = np.sqrt(power), np.sqrt(uncertainty)
    left = units.recoil(large, np.maximum(0., length-spread)**2, totals["drifts"], precision, risk=RISK)
    right = units.recoil(small, (length+spread)**2, totals["drifts"], precision, risk=RISK)
    r = [left[0] if left else 0., right[1]] if right else right
    return dict(stars=len(stars), pairs=len(pairs), inputs=rows, precision=precision.tolist(),
                material=q, fluctuation=r)


def measure(root, level):
    first, second, *held = [s for l, s in archive.RUNS if l == level]
    faces, pilot, _, source = flight.delivery(root, level, first)
    pilot = pilot[:, :, 1].copy()
    ports, measured, _, other = flight.full_delivery(root, level, second)
    if faces != ports:
        raise ValueError("unmatched addresses")
    fit = calibrate(faces, pilot, measured)
    del measured

    def tests():
        for seed in held:
            sites, tape, flux, _, info = archive.reports(root, level, seed)
            if sites != faces:
                raise ValueError("displaced calibration")
            yield tape, flux, info

    return dict(level=level, projections=source, calibration=other,
                pin=fit.pin, radius=fit.radius, worst_side=float(fit.error.max()),
                **compare(fit, sides(faces), tests()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    levels = []
    for level in range(5):
        row = measure(args.archive, level)
        print(level, row["material"], row["fluctuation"], flush=True)
        levels.append(row)
    result = dict(law="Unison Arc", pulse=archive.PULSE, quiet=archive.QUIET, risk=RISK, levels=levels)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
