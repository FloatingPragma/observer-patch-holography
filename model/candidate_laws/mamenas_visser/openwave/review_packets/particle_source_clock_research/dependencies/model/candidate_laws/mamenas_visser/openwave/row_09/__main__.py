"""Compare joint heavy and light transition records with cold-parent releases."""
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ..clock_readout import angle_read, material_hand, run_cli, signed_error
from ..row_02.acquisition import histogram

EDGE = (0, 1)
ACTIVE = math.sqrt(2)
SHOTS = 2**20
COMPARISONS = 4096
STOPS = (0, 1, 2, 4, 8, 16, 32, 64)
SEEDS = (49091, 49092)
LEVELS = ("minus", "axial", "plus")
HOT, COLD, UP = 2, 1, 2


def frame(edge, sector):
    """Columns are the minus, axial and plus modes; the edge fixes their relative phase."""
    a, b = law.port_vectors()[sector][list(edge)]
    n = (a + b) / 4 + ACTIVE * np.cross(a, b) / 8
    n /= np.linalg.norm(n)
    x = (a - b) / np.linalg.norm(a - b)
    y = np.cross(n, x)
    return np.column_stack(((x - 1j * y) / math.sqrt(2), n, (x + 1j * y) / math.sqrt(2)))


def active_service(edge, exchange):
    ops = law.seam_kraus(edge, ACTIVE)
    pair = np.kron(ops[0][:3, :3], ops[1][3:, 3:])
    if exchange:
        modes = np.kron(frame(edge, 0), frame(edge, 1))
        swap = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
        pair = modes @ swap @ modes.conj().T @ pair
    return pair


def release(parent, alternating, exchange):
    """Average fresh single-comparison bookings on the sharp, opposite-sector pair."""
    meters = np.kron(frame(EDGE, 0), frame(EDGE, 1))
    v = meters[:, 3 * parent + COLD]
    rho = np.outer(v, v.conj())
    gates = [active_service(edge, exchange) for edge in (EDGE, EDGE[::-1])]
    rows = {}
    for visit in range(STOPS[-1] + 1):
        if visit in STOPS:
            # Fourth sign at either meter is the wrong-sector outcome.
            p = np.zeros((4, 4))
            p[:3, :3] = np.diag(meters.conj().T @ rho @ meters).real.reshape(3, 3)
            rows[visit] = p
        if visit < STOPS[-1]:
            u = gates[visit % 2 if alternating else 0]
            rho = (rho + u @ rho @ u.conj().T) / 2
    return rows


def captured_probe(rng, p):
    """Fresh copies: joint parent, receiver level, and a further SWAP on that collapsed level."""
    modes = frame(EDGE, 1)
    result = {}
    for sign in (0, 2):
        minus = (1 - abs(modes[:, sign].conj() @ modes) ** 2) / 2
        joint = np.zeros((4, 4, 2))
        joint[:, :3, 1] = p[:, :3] * minus
        joint[:, :, 0] = p - joint[:, :, 1]
        result[LEVELS[sign]] = histogram(rng, joint, SHOTS)
    return result


def signed_probe(banks, select):
    rates = []
    for ref in ("minus", "plus"):
        counts = np.asarray(banks[ref]["draws"])[select].reshape(-1, 2).sum(axis=0)
        if not counts.sum():
            return None
        rates.append((counts[1] / counts.sum(), signed_error(counts.sum(), COMPARISONS) / 2))
    (minus, a), (plus, b) = rates
    value, error = 2 * (minus - plus), 2 * (a + b)
    return {"polarization": value, "interval_99": [value - error, value + error]}


def run():
    """Replay the heavy-parent release, cold controls, standards and matched conversion."""
    panels = {}
    for label, alternating, exchange in (
        ("forward", False, False), ("alternating", True, False), ("exchange", True, True)
    ):
        panels[label] = [release(parent, alternating, exchange) for parent in (COLD, HOT)]

    labs = []
    summary = {}
    for label, (cold, hot) in panels.items():
        far_diff = [hot[n].sum(0)[UP] - cold[n].sum(0)[UP] for n in STOPS]
        summary[label] = {
            "hot_receiver_up_at_8": hot[8][:, UP].sum(),
            "cold_receiver_up_at_8": cold[8][:, UP].sum(),
            "hot_parent_lower_and_light_up_at_8": hot[8][:HOT, UP].sum(),
            "hot_parent_lower_and_light_up_at_64": hot[64][:HOT, UP].sum(),
            "hot_minus_cold_light_up_at_1": far_diff[1],
            "max_absolute_hot_cold_receiver_difference": max(
                float(np.max(abs(hot[n].sum(0) - cold[n].sum(0)))) for n in STOPS),
        }
    if (summary["alternating"]["max_absolute_hot_cold_receiver_difference"] > 2e-12
            or summary["exchange"]["hot_minus_cold_light_up_at_1"] < 0.4):
        raise ArithmeticError("source dependence disagrees with the local-product or conversion law")

    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        phases = [material_hand(EDGE, b, ACTIVE, 1, rng, SHOTS) for b in (0, 1)]
        heavy, light = [angle_read(bank, COMPARISONS) for bank in phases]
        ratios = [light[0] / heavy[1], light[1] / heavy[0]]
        if not 0 < ratios[0] < (3 - math.sqrt(5)) / 2 < ratios[1] < 1:
            raise ArithmeticError("two measured phase gaps miss their calibrated ratio")
        laboratory = {"seed": seed, "reference_quadratures": phases, "light_over_heavy_99": ratios}
        standards = {}
        for m, level in enumerate(LEVELS):
            prepared = np.zeros((4, 4))
            prepared[COLD, m] = 1
            banks = captured_probe(rng, prepared)
            standards[level] = {"banks": banks, "read": signed_probe(banks, np.s_[:, :])}
        laboratory["independent_signed_standards"] = standards
        measurements = {}
        for label, sources in panels.items():
            trials = {}
            for source, rows in zip(("cold", "hot"), sources, strict=True):
                trials[source] = {str(n): histogram(rng, rows[n], SHOTS) for n in STOPS}
            readings = {}
            for n in STOPS:
                c, h = [np.array(trials[k][str(n)]["draws"]) / SHOTS for k in ("cold", "hot")]
                diff = (h - c)[:, UP].sum()
                error = signed_error(SHOTS, COMPARISONS)  # two Bernoulli rates
                readings[str(n)] = {
                    "hot_minus_cold_light_up_99": [diff - error, diff + error],
                    "hot_lower_parent_and_light_up": h[:HOT, UP].sum(),
                }
                expected = (sources[1][n] - sources[0][n])[:, UP].sum()
                if abs(diff - expected) > error:
                    raise ArithmeticError("receiver excess outside simultaneous sampling allowance")
            probe = captured_probe(rng, sources[1][8])
            measurements[label] = {
                "parent_by_receiver": trials, "record_readings": readings,
                "captured_probe_at_8": probe,
                "signed_receiver_at_8": signed_probe(probe, np.s_[:, :]),
                "signed_at_8_given_lower_parent_by_receiver_level": {
                    level: signed_probe(probe, np.s_[:HOT, m]) for m, level in enumerate(LEVELS)},
            }
        laboratory["releases"] = measurements
        labs.append(laboratory)
    return {
        "schema": "mv.openwave.09.release.v1", "law": law.NAME, "edge": EDGE, "shots": SHOTS,
        "stops": STOPS, "levels": [*LEVELS, "other_sector"], "seeds": SEEDS,
        "single_booking": {"aa_plus": 1, "bb_plus": 1, "ab_plus_probability": 0.5,
                           "contrast_for_ab_plus_minus": [0, ACTIVE]},
        "summary": summary, "labs": labs,
    }


if __name__ == "__main__":
    run_cli(__file__, run)
