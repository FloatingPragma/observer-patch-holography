"""Identify the commissioned face response from five observers' signed seam records."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from tools.strict_json import load, loads
from ...receipts import matches


HERE = Path(__file__).resolve().parent
SURVEY = HERE.parents[1] / "row_26/instrumented_survey/wide-readings.json"
TRAIN_LAST, HELD_LAST, SHUTTER_LAST = 21, 36, 12


def require(condition, message):
    if not condition:
        raise ValueError(message)


def circuit(archive):
    """Oriented boundary D, face Gram K, five seam heads and five wound faces."""
    edges = [tuple(edge) for edge in archive["edges"]]
    faces = archive["faces"]
    boundary = np.zeros((len(edges), len(faces)), dtype=object)
    for j, face in enumerate(faces):
        for a, b in zip(face, face[1:] + face[:1], strict=True):
            boundary[edges.index(tuple(sorted((a, b)))), j] = 1 if a < b else -1
    taps = [edges.index(tuple(edge)) for _, _, edge in archive["installations"]]
    windings = -3 * np.eye(len(faces), dtype=object)[:, archive["instrument_faces"]]
    return boundary.T @ boundary, boundary[taps], windings


def polynomial_rows(last):
    """Coefficients of 9**t times the electric response polynomial P_t(K)."""
    rows = [[1], [9, -1]]
    for t in range(1, last):
        a = rows[t] + [0]
        shifted = [0] + rows[t]
        b = rows[t - 1] + [0, 0]
        rows.append([18*x - y - 81*z for x, y, z in zip(a, shifted, b, strict=True)])
    return rows[:last + 1]


def observed_moments(readings, polynomials):
    """Triangular inversion uses only the supplied training prefix."""
    moments = []
    for t, coefficients in enumerate(polynomials):
        scaled = readings[t] * 9**t
        residual = scaled - sum(a*m for a, m in zip(coefficients[:-1], moments, strict=True))
        signed = residual * coefficients[-1]  # leading coefficient is (-1)**t
        moments.append(signed)
    return moments


def observed_relation(moments, bound):
    """First dependent Hankel column, with all channels and usable time shifts."""
    rows = []
    for shift in range(len(moments) - bound):
        rows.extend(zip(*(m.ravel() for m in moments[shift:shift + bound + 1]), strict=True))
    reduced, pivots = sp.Matrix(rows).rref()
    degree = next((k for k in range(bound + 1) if k not in pivots), None)
    require(degree is not None and degree > 0, "Training did not identify a recurrence")
    coeff = [-reduced[i, degree] for i in range(degree)] + [sp.Integer(1)]
    require(all(v.q == 1 for v in coeff), "Nonintegral annihilator")
    return [int(v) for v in coeff]


def time_series(native, ports):
    # Native data have launch, appointment, receiver axes. Internally each
    # measurement is a receiver by launch matrix at a single appointment.
    samples = np.array(native, dtype=object)
    require(samples.shape == (ports, HELD_LAST + 1, ports), "Wrong native sample domain")
    return np.vectorize(Fraction, otypes=[object])(samples).transpose(1, 2, 0)


def inverse_spectrum(readings, gram, heads, inputs):
    polynomials = polynomial_rows(HELD_LAST)
    moments = observed_moments(readings[:TRAIN_LAST + 1], polynomials[:TRAIN_LAST + 1])
    coeff = observed_relation(moments, len(gram))
    degree = len(coeff) - 1
    # By Cayley-Hamilton, invisibility of p(K)B for dim(K) successive
    # moments implies invisibility for every subsequent appointment.
    residue = inputs.copy()
    for c in reversed(coeff[:-1]):
        residue = gram @ residue + c*inputs
    kills_launches = not residue.any()
    for _ in range(len(gram)):
        require(not (heads @ residue).any(), "Observable mode absent from training")
        residue = gram @ residue
    for t in range(degree, HELD_LAST + 1):
        predicted = -sum(c*m for c, m in zip(coeff[:-1], moments[t-degree:t], strict=True))
        if t < len(moments):
            require(np.array_equal(predicted, moments[t]), "Inconsistent training moment")
        else:
            moments.append(predicted)
        if t > TRAIN_LAST:
            scaled = sum(a*m for a, m in zip(polynomials[t], moments[:t+1], strict=True))
            require(np.array_equal(scaled, readings[t]*9**t), "Held boundary record differs")
    return dict(training=[0, TRAIN_LAST], held=[TRAIN_LAST + 1, HELD_LAST],
                held_signed_readings=(HELD_LAST - TRAIN_LAST)*heads.shape[0]*inputs.shape[1],
                minimal_moment_polynomial_ascending=coeff, degree=degree,
                annihilates_launched_face_vectors=kills_launches,
                all_appointment_certificate_length=len(gram))


def scaled_signals(gram, heads, inputs, parked, last):
    """Return exact records, all scaled to the common denominator 9**last."""
    weighted = gram.copy()
    if parked is not None:
        weighted[parked] = 0
    a = inputs
    b = 9*a - weighted @ a
    signals = [heads @ a * 9**last]
    for t in range(1, last + 1):
        signals.append(heads @ b * 9**(last-t))
        a, b = b, 18*b - weighted @ b - 81*a
    return np.array(signals, dtype=object)


def native_digest(scaled):
    numerators = scaled.transpose(2, 0, 1)
    denom = 9**(len(scaled) - 1)
    words = [[[str(Fraction(x, denom)) for x in row] for row in arm] for arm in numerators]
    return sha256(json.dumps(words, separators=(",", ":")).encode()).hexdigest()


def shutter_identification(gram, heads, inputs, digests):
    labels = ["intact"] + [str(i) for i in range(len(gram))]
    require(set(labels) == set(digests), "Wrong shutter population")
    signals = []
    for label in labels:
        parked = None if label == "intact" else int(label)
        s = scaled_signals(gram, heads, inputs, parked, SHUTTER_LAST)
        require(native_digest(s) == digests[label], f"Collider disagreement for {label}")
        signals.append(s)
    pairs = list(combinations(range(len(labels)), 2))
    # Each entry gives the first appointment at which that receiver can
    # distinguish the two preparations, using any of the five launches.
    first = np.full((len(pairs), len(heads)), SHUTTER_LAST + 1, dtype=int)
    margins = []
    for i, (a, b) in enumerate(pairs):
        delta = abs(signals[a] - signals[b])
        margins.append(delta.max())
        for r in range(len(heads)):
            nonzero = np.flatnonzero(delta[:, r, :].any(axis=1))
            if len(nonzero):
                first[i, r] = nonzero[0]
    by_network = first.min(axis=1)
    networks = []
    for n in range(1, len(heads) + 1):
        networks = [list(group) for group in combinations(range(len(heads)), n)
                    if first[:, group].min(axis=1).max() <= SHUTTER_LAST]
        if networks:
            break
    return dict(appointments=[0, SHUTTER_LAST], pair_count=len(pairs),
                indistinguishable=[[labels[a], labels[b]] for (a, b), t in zip(pairs, by_network, strict=True)
                                   if t > SHUTTER_LAST],
                first_difference_counts={str(t): int((by_network == t).sum())
                                         for t in sorted(set(by_network)) if t <= SHUTTER_LAST},
                minimum_receiver_sets=networks,
                minimum_pairwise_sup_distance=str(Fraction(min(margins), 9**SHUTTER_LAST)))


def gain_derivative(gram, heads, inputs):
    """Exact Jacobian of integer boundary moments for diag(w) K at w=1."""
    n = len(gram)
    z = inputs
    tangents = np.zeros((n, *inputs.shape), dtype=object)
    rows, labels = [], []
    for k in range(1, SHUTTER_LAST + 1):
        z = gram @ z
        tangents = gram @ tangents
        for face in range(n):
            tangents[face, face] += z[face]
        measured = heads @ tangents
        for r, e in np.ndindex(measured.shape[1:]):
            rows.append(measured[:, r, e].tolist())
            labels.append([k, r, e])
    jac = sp.Matrix(rows)
    _, basis = jac.T.rref()
    _, cols = jac[list(basis), :].rref()
    minor = jac.extract(basis, cols).det(method="domain-ge")
    return dict(face_count=n, rank=len(basis), moment_receiver_launch=[labels[i] for i in basis],
                independent_face_columns=list(cols), determinant=str(minor),
                invisible_tangent_basis=[[str(x) for x in v] for v in jac.nullspace()])


def report(native):
    from .face_gains import recover

    source = SURVEY.read_bytes().replace(b"\r\n", b"\n")
    survey = loads(source.decode("utf-8"))
    archive = survey["archive"]
    require(native["survey_sha256_lf"] == sha256(source).hexdigest()
            and native["manifests"] == survey["manifests"]
            and native["release"] == survey["release"]
            and native["ordinary_rows_sha256"] == archive["ordinary_rows_sha256"],
            "The transfer acquisition and the enrolled survey differ")
    gram, heads, inputs = circuit(archive)
    stations = [x[0] for x in archive["installations"]]
    require(native["stations"] == stations and native["head_edges"] == [x[2] for x in archive["installations"]],
            "Station or seam ordering differs from the survey")
    records = time_series(native["signed"], len(heads))
    changed = time_series(native["changed_signed"], len(heads))
    solutions = {}
    for label, series in [("native", records), ("changed_step", changed)]:
        moments = observed_moments(series[:8], polynomial_rows(7))
        gains = recover(gram, heads, inputs, moments)
        weighted = np.diag([Fraction(x) for x in gains]) @ gram
        q = inputs
        q_next = q - (weighted @ q) * Fraction(1, 9)
        for t in range(1, HELD_LAST + 1):
            if t > 7:
                require(np.array_equal(heads @ q_next, series[t]),
                        f"Recovered gains fail the held {label} transfer")
            q, q_next = q_next, 2*q_next - (weighted @ q_next) * Fraction(1, 9) - q
        solutions[label] = dict(gains=gains, held_appointments=[8, HELD_LAST],
                                held_signed_readings=(HELD_LAST - 7)*len(heads)**2)
    return dict(stations=stations,
                spectrum=inverse_spectrum(records, gram, heads, inputs),
                shutters=shutter_identification(gram, heads, inputs, native["shutter_hashes"]),
                face_gain_derivative=gain_derivative(gram, heads, inputs),
                recovered_face_gains=solutions)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path, default=HERE / "native.json", help="Collider transfer acquisition")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = report(load(args.native))
    dest = HERE / "tomography.json"
    if args.write:
        dest.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    else:
        require(matches(dest, result), "Tomography deposit differs")
    print(json.dumps({k: result[k] for k in ("spectrum", "shutters")}, indent=2))


if __name__ == "__main__":
    main()
