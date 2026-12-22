"""Local quadrature records and the joint phase of two separated preparations."""
from itertools import product

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import cell

from .acquisition import SHOTS, analyzers, geometry, histogram, mode_frame, projector

ALPHA = .01
BANK_LIMIT = 256
APPOINTMENTS = (1, 4, 11)
GOLDEN_SQUARE = (3 + np.sqrt(5)) / 2
SIGNS = np.array([1, -1, 0])


def port_series(port, sector, contrast, bits, *, scale=1., reverse=False):
    """Service one returned port and retain all the terminal detector outcomes."""
    edge = (port, cell().neighbours[port][0])
    operators = mv.seam_kraus(edge, contrast)
    if scale != 1:
        gamma, delta = mv.cell_seam_terms(edge)
        h = (1j * contrast * gamma + contrast**2 * delta)[3:, 3:]
        u = sum(operators)
        u[3:, 3:] = expm(1j * mv.THETA * scale * h)
        operators = mv.kraus(u)
    axial, circular = mode_frame(edge, sector, contrast)
    if reverse:
        circular = circular.conj()
    start = projector((axial + circular) / np.sqrt(2))
    effects = {hand: analyzers(axial, circular, hand) for hand in ("X", "Y")}
    density, accepted, readings = start, 0, {}
    for bit in bits:
        if bit:
            density = mv.channel(operators, density)
            accepted += 1
            if accepted in APPOINTMENTS:
                readings[accepted] = {hand: np.array([mv.probability(density, e) for e in bank])
                                      for hand, bank in effects.items()}
    if set(readings) != set(APPOINTMENTS):
        raise ArithmeticError("a public clock did not reach all appointments")
    return readings


def mean_readings(series, n, hand):
    return np.mean([item[n][hand] for item in series.values()], axis=0)


def mean_pairs(left, right, partners, n, hands):
    # Independent localized sources, a common public clock and disjoint native channels.
    # Conditional on the two measured addresses, terminal frequencies are a tensor product.
    return np.mean([np.outer(left[a][n][hands[0]], right[b][n][hands[1]]) for a, b in partners], axis=0)


def read_bank(rng, probability, distance_counts=None):
    admitted = SHOTS
    rejected = []
    if distance_counts is not None:
        counts = histogram(rng, distance_counts / sum(distance_counts))["draws"]
        rejected, admitted = counts[:2], counts[2]
    bank = histogram(rng, probability, admitted)
    return {**bank, "draws_at_distances_1_and_2_outside_antipodal_bank": rejected,
            "admitted": admitted}


def signed_mean(bank, joint):
    weights = np.outer(SIGNS, SIGNS) if joint else SIGNS
    observed = np.sum(weights * np.asarray(bank["draws"])) / bank["admitted"]
    exact = np.sum(weights * np.asarray(bank["probability"]))
    radius = np.sqrt(2 * np.log(2 * BANK_LIMIT / ALPHA) / bank["admitted"])
    return observed, exact, radius


def angle(banks, joint):
    means = {h: signed_mean(b, joint) for h, b in banks.items()}
    if joint:
        x = np.array(means["XX"]) - np.array(means["YY"])
        y = np.array(means["XY"]) + np.array(means["YX"])
        x[2] = means["XX"][2] + means["YY"][2]
    else:
        x, y = means["X"], means["Y"]
    norm = np.hypot(x[0], y[0])
    error = np.hypot(x[2], y[2])
    if error >= norm:
        raise ArithmeticError("phase unresolved on the observed quadratures")
    return {"angle": np.arctan2(y[0], x[0]), "radius": np.arcsin(error / norm),
            "computed_angle": np.arctan2(y[1], x[1]), "observed_visibility": norm}


def rates(series):
    """Choose a winding only when the measured one-tick interval resolves it."""
    first = series[1]["phase"]
    low, high = first["angle"] - first["radius"], first["angle"] + first["radius"]
    rates_by_n = {}
    for ticks, row in series.items():
        phase = row["phase"]
        kmin = int(np.ceil((ticks * low - phase["angle"] - phase["radius"]) / (2*np.pi)))
        kmax = int(np.floor((ticks * high - phase["angle"] + phase["radius"]) / (2*np.pi)))
        if kmin != kmax:
            raise ArithmeticError(f"one-tick and {ticks}-tick records give no unique common winding")
        rate = (phase["angle"] + 2*np.pi*kmin) / ticks
        exact = (phase["computed_angle"] + 2*np.pi*kmin) / ticks
        radius = phase["radius"] / ticks
        rates_by_n[ticks] = {"radians_per_tick": rate, "interval": [rate-radius, rate+radius],
                             "computed_radians_per_tick": exact, "winding": kmin}
    return rates_by_n


def collect(rng, contrast, detuned, bits, distance_counts):
    _, _, left, right = geometry()
    partners = list(zip(left, right, strict=True))
    requested = {
        "excess": (1, contrast, 1., False), "vacancy": (0, contrast, 1., False),
        "reverse_helicity": (1, contrast, 1., True), "twice_second_triplet": (1, contrast, 2., False),
        "matched_gap_control": (1, contrast, GOLDEN_SQUARE, False), "changed_stock": (1, detuned, 1., False),
    }
    performances = {name: {a: port_series(a, sector, s, bits, scale=scale, reverse=reverse) for a in range(12)}
                    for name, (sector, s, scale, reverse) in requested.items()}
    panels = {}
    for name, series in performances.items():
        rows = {}
        for n in APPOINTMENTS:
            banks = {h: read_bank(rng, mean_readings(series, n, h)) for h in ("X", "Y")}
            rows[n] = {"banks": banks, "phase": angle(banks, False)}
        panels[name] = {"appointments": rows, "rate": rates(rows)}
    for name, other in (("separated", "excess"), ("one_stock_detuned", "changed_stock")):
        rows = {}
        for n in APPOINTMENTS:
            banks = {}
            for h, j in product("XY", repeat=2):
                p = mean_pairs(performances["excess"], performances[other], partners, n, (h, j))
                banks[h+j] = read_bank(rng, p, distance_counts)
            rows[n] = {"banks": banks, "phase": angle(banks, True)}
        panels[name] = {"appointments": rows, "rate": rates(rows)}
    return panels


def ratio(bank, anchor):
    # All positive candidates are compared at the four-tick appointment.
    line, ref = bank["rate"][4], anchor["rate"][4]
    if min(*line["interval"], *ref["interval"]) <= 0:
        raise ArithmeticError("the positive gap ratio is unresolved")
    lo, hi = line["interval"]
    a, b = ref["interval"]
    return {"energy_at_511_anchor_keV": 511 * line["radians_per_tick"] / ref["radians_per_tick"],
            "interval_keV": [511 * lo/b, 511 * hi/a],
            "computed_energy_keV": 511 * line["computed_radians_per_tick"] / ref["computed_radians_per_tick"]}
