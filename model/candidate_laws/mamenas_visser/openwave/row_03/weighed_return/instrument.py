"""Cartesian terminal records, winding resolution, and the independent optical mass reader."""

import gzip
import hashlib
import json
import math
from itertools import combinations

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.observer_metrology.mass import (
    __main__ as mass,
)
from model.candidate_laws.mamenas_visser.openwave.observer_metrology.mass import optics
from model.candidate_laws.mamenas_visser.openwave.row_02.acquisition import histogram
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as rest,
)

MESH = optics.MESH
SHOTS = 2**30
BUDGET = 65536
EPS = math.sqrt(2 * math.log(2 * BUDGET / 0.01) / SHOTS) + 1e-12
TRAIN = (0, 1, MESH, 16 * MESH, 48 * MESH)
HELD = (7 * MESH + 11, 31 * MESH + 5)


def loaded_source():
    raw = rest.sphere.EXCERPT.read_bytes()
    optical = json.loads((mass.HERE / "results.json").read_bytes())
    spectrum = gzip.decompress((mass.HERE / "scans.json.gz").read_bytes())
    stocks = json.loads((rest.HERE / "results.json").read_bytes())
    if hashlib.sha256(raw).hexdigest() != optical["cell_excerpt_sha256"]:
        raise ValueError("wrong sphere preparation")
    if hashlib.sha256(spectrum).hexdigest() != optical["scans_sha256_uncompressed"]:
        raise ValueError("wrong optical survey")
    booking = stocks["bookings"][str(MESH)]
    aa, bb, ab = booking["minus_aa_bb_ab"]
    contrast = math.sqrt((4 * ab - 2 * aa - 2 * bb) / booking["shots"])
    if contrast != optical["contrast"] or stocks["ports"] != list(mass.PORTS):
        raise ValueError("the replayed stocks or source selection differ")
    return json.loads(raw), optical, json.loads(spectrum)["labs"], stocks["clock_bits"]


def source(excerpt, port, contrast):
    tape = rest.sphere.steps(excerpt)
    sector = rest.sphere.first_word(excerpt)[port]
    formation, _ = rest.material(tape, port, sector, math.sqrt(2))
    u, fired = rest.material(tape, port, sector, contrast)
    raw = formation @ np.eye(3)[0]
    axial, circular, coin = rest.modes(u)

    # A deterministic phase convention for the readback of Cartesian tomography.
    # A common change in this convention cancels from every estimated phase advance.
    def fixed(v):
        return v * np.exp(-1j * np.angle(v[np.argmax(abs(v))]))

    modes = np.column_stack([fixed(axial), *(fixed(v) for v in circular.T)])
    return u, raw, modes, coin, fired


def cartesian_probabilities(rho):
    """Ideal conditional terminal probabilities in the registered fixed axes."""
    measurements = {}
    for i, j in combinations(range(3), 2):
        for label, phase in (("x", 1), ("y", 1j)):
            positive = (np.eye(3)[i] + phase * np.eye(3)[j]) / math.sqrt(2)
            negative = (np.eye(3)[i] - phase * np.eye(3)[j]) / math.sqrt(2)
            probs = [
                np.vdot(v, rho @ v).real
                for v in (positive, negative, np.eye(3)[3 - i - j])
            ]
            measurements[f"{label}{i}{j}"] = probs
    measurements["basis"] = np.diag(rho).real
    return measurements


def cartesian(rho, rng, keep=None):
    """Complete qutrit instrument; record other-sector outcomes and source refusals."""
    records = {}
    for name, probs in cartesian_probabilities(rho).items():
        # Refusal is one visible outcome on every launched copy.
        hit = 1.0 if keep is None else keep
        records[name] = histogram(rng, [*(hit * np.array(probs)), 0, 1 - hit], SHOTS)[
            "draws"
        ]
    return records


def coherence(records, axial, circle):
    mean = np.diag(np.asarray(records["basis"][:3], dtype=complex) / SHOTS)
    for i, j in combinations(range(3), 2):
        pairs = [records[f"{s}{i}{j}"] for s in ("x", "y")]
        x, y = ((row[0] - row[1]) / SHOTS for row in pairs)
        mean[j, i] = (x + 1j * y) / 2
        mean[i, j] = mean[j, i].conjugate()
    # Relative record z is the unnormalized off-diagonal coherence of ALL starts.
    z = 2 * np.vdot(axial, mean @ circle)
    # 3 diagonal probabilities have errors <= eps/2, six off-diagonals
    # have real and imaginary errors <= eps/2 on the simultaneous event.
    return z, math.sqrt(15) * EPS


def difference(initial, terminal):
    z, a = initial
    zz, b = terminal
    if abs(z) <= a or abs(zz) <= b:
        return None
    angle = np.angle(zz * z.conjugate())
    d = math.asin(a / abs(z)) + math.asin(b / abs(zz))
    return [float(angle - d), float(angle + d)]


def unwrap(phases):
    """Intersect every winding compatible with the actual earlier measurements."""
    interval = [0.0, math.pi * MESH]
    for count in TRAIN[1:]:
        a, b = phases[count]
        dt = count / MESH
        lo = math.ceil((dt * interval[0] - b) / math.tau)
        hi = math.floor((dt * interval[1] - a) / math.tau)
        if lo != hi:
            raise ArithmeticError(f"no unique winding at {count} completed words")
        interval = [
            max(interval[0], (a + lo * math.tau) / dt),
            min(interval[1], (b + lo * math.tau) / dt),
        ]
    return interval


def phase_discrepancy(measured, forecast):
    """Distance to the nearest phase representative, including both interval widths."""
    k = round((sum(forecast) - sum(measured)) / (2 * math.tau))
    return [
        measured[0] + math.tau * k - forecast[1],
        measured[1] + math.tau * k - forecast[0],
    ]


def optical_winding(record):
    residue = 0
    for bit, (sep, prior, refusals, positive, negative) in enumerate(
        record["translation_counts"]
    ):
        assert positive + negative + refusals == optics.SHOTS
        assert sep == optics.SITES // (2 ** (bit + 1)) and prior == residue
        n = positive + negative
        assert abs(positive - negative) > math.sqrt(2 * n * optics.LOG)
        if negative > positive:
            residue += 2**bit
    return residue - optics.SITES if residue >= optics.SITES // 2 else residue


def optical_frequency(record):
    bounds = None
    for key, dt in (("short", 1), ("long", 16)):
        counts = record[key]["counts_refused_positive_negative_XY"]
        assert all(sum(row) == optics.PHASE_SHOTS for row in counts)
        z = complex(*[(p - m) / (p + m) for _, p, m in counts])
        radius = math.sqrt(sum(2 * optics.LOG / (p + m) for _, p, m in counts))
        angle, error = np.angle(z), math.asin(radius / abs(z))
        if bounds is None:
            bounds = [angle - error, angle + error]
        else:
            a = math.ceil((dt * bounds[0] - angle - error) / math.tau)
            b = math.floor((dt * bounds[1] - angle + error) / math.tau)
            if a != b:
                raise ValueError("unresolved optical branch")
            bounds = [
                max(bounds[0], (angle + a * math.tau - error) / dt),
                min(bounds[1], (angle + a * math.tau + error) / dt),
            ]
    return bounds


def recoil(raw_scan, row):
    for bank in raw_scan:
        winners = [back / (back + forward) for _, refuse, forward, back in bank]
        assert all(
            refuse + forward + back == optics.SHOTS for _, refuse, forward, back in bank
        )
        winner = bank[int(np.argmax(winners))]
    mag, refused, fwd, back = winner
    assert mag == row["winning_magnitude"]
    n = back + fwd
    lower = back / n - math.sqrt(optics.LOG / (2 * n))
    magnitude = math.pi / (optics.STAGES[-1][0] * MESH)
    width = MESH * math.asin(2 * math.sin(magnitude / 2) / math.sqrt(lower))
    i, j = [
        optical_winding(row["signed_optical_rulers"][k])
        for k in ("incoming", "outgoing")
    ]
    if i * j >= 0 or abs(j) != mag:
        raise ValueError("the optical momentum transfer was unresolved")
    momentum = abs(i - j) * optics.FREQUENCY_UNIT
    a, b = [
        optical_frequency(row["optical_clocks"][k]) for k in ("incoming", "outgoing")
    ]
    transfer = [a[0] - b[1] - width, a[1] - b[0] + width]
    result = {
        "signed_windings": [i, j],
        "momentum": momentum,
        "energy_transfer": transfer,
        "winning_counts": [refused, fwd, back],
    }
    if transfer[0] > 0:
        result["finite_mass"] = [
            MESH * rest.finite_gap(momentum / MESH, t / MESH)
            for t in reversed(transfer)
        ]
        result["continuum_mass"] = [
            rest.continuum_mass(momentum, t, 1) for t in reversed(transfer)
        ]
    return result
