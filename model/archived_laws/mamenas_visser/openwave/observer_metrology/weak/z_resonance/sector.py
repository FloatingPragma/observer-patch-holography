"""Test a compensated source encoding against two isotropic sector receivers."""
import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from . import instrument as m

SEEDS = (1040383, 1040401)
LIMIT = 2**16
TAIL = 0.01 / (2 * LIMIT)


def calibrations(port, far, rng):
    """Record terminal wrong-sector, bright and dark outcomes in each clamped service."""
    family = law.seam_kraus(tuple(sorted((port, far))), np.sqrt(2))
    clamps = np.empty((2, 3, 2, 3), dtype=np.int64)
    probabilities = np.empty((2, 3, 2, 3))
    for sector in range(2):
        for axis in range(3):
            index = 3 * sector + axis
            ray = np.eye(6)[index]
            for fired, turned in enumerate((ray, family[sector] @ ray)):
                same = np.linalg.norm(law.SECTORS[sector] @ turned)**2
                bright = abs(np.vdot(ray, turned))**2
                probs = np.array([bright, same - bright, 1 - same])
                probabilities[sector, axis, fired] = probs
                clamps[sector, axis, fired] = m.draw(rng, probs)
    return clamps, probabilities, family


def acquisitions(cell, port, far, b, rng):
    clamps, terminal, operators = calibrations(port, far, rng)
    tape = sphere.steps(cell)
    # The spectator is two or more internal edges from both ends of the collision.
    neighbours = {p for edge in law.LABELLING if port in edge or far in edge for p in edge}
    spectator = next(p for p in range(12) if p not in neighbours)
    hist = np.empty((2, 2, m.T, 3, 5), dtype=np.int64)
    for source, initial in enumerate(m.circular(b)):
        sector = source
        word, _ = m.rest.material(tape, port, sector, np.sqrt(2))
        incident = initial
        for stop in range(m.T):
            extended = np.zeros(6, complex)
            extended[3*sector:3*sector+3] = incident
            emitter_ok = [np.linalg.norm(law.SECTORS[sector] @ v)**2
                          for v in (extended, operators[sector] @ extended)]
            # The separately prepared spectator is left untouched in sector 1−sector.
            for receiver in range(2):
                for axis in range(3):
                    overlap = abs(extended[3*receiver + axis])**2
                    p_minus = (1 - overlap) / 2
                    event = np.array([1-p_minus, p_minus]) * emitter_ok
                    bright_dark = terminal[receiver, axis, :, :2] * event[:, None]
                    recorded = np.r_[bright_dark.ravel(), 1 - bright_dark.sum()]
                    hist[receiver, source, stop, axis] = m.draw(rng, recorded)
            incident = word @ incident
    return {"spectator": spectator, "local_spectator_marks_L_R": [[0, 1], [1, 0]],
            "clamps": clamps, "joint": hist}


def normalized_booking(rate, clamps):
    """Infer the mixing weight using both independently counted terminal clamps."""
    off, on = clamps[..., 0, :], clamps[..., 1, :]
    lower_efficiency = on[..., 1] - off[..., 2]
    if np.any(lower_efficiency <= 0):
        raise ValueError("Clamped turn has unresolved terminal efficiency")
    observed = (rate[..., 0] - off[..., 0]) / (on[..., 0] - off[..., 0])
    low = np.maximum(0, rate[..., 1] - off[..., 2]) / (on[..., 2] - off[..., 1])
    high = (rate[..., 2] - off[..., 1]) / lower_efficiency
    return np.stack((observed, low, np.minimum(1, high)), axis=-1)


def reads(bank, frequency):
    hist = bank["joint"]
    clamp_p = m.proportion(bank["clamps"][..., 1], m.SHOTS, TAIL)
    dark = m.proportion(hist[..., 1] + hist[..., 3], m.SHOTS, TAIL)
    public = m.proportion(hist[..., 2] + hist[..., 3], m.SHOTS, TAIL)
    blind = normalized_booking(dark, clamp_p[:, None, None])
    # Three separate, equally weighted, coordinate preparations per sector.
    blindly = blind.mean(axis=3)
    direct = public.mean(axis=3)
    output = {}
    for r in range(2):
        av_blind = blindly[r].mean(axis=1)
        av_direct = direct[r].mean(axis=1)
        output[str(r)] = {"time_averaged_blind_L_R": av_blind, "time_averaged_public_L_R": av_direct,
                          "asymmetry_blind": m.asymmetry(*av_blind),
                          "asymmetry_public": m.asymmetry(*av_direct),
                          "Z_frequency_blind_L_R": [m.fourier(x, frequency) for x in blindly[r]],
                          "held_time_intervals_overlap": int(((blindly[r, ..., 1] <= direct[r, ..., 2]) &
                                                             (direct[r, ..., 1] <= blindly[r, ..., 2])).sum())}
    both = blindly.mean(axis=(0, 2))
    return {"receivers": output, "asymmetry_blind_both_receivers": m.asymmetry(*both),
            "minimum_full_turn_efficiency_lower": float(clamp_p[:, :, 1, 1].min()),
            "wrong_committed_mark_events": int(hist[..., 4].sum()),
            "original_launches": int(hist.sum())}


def run(stock, primary, held):
    stations = [np.random.default_rng(s) for s in SEEDS]
    summary = {"seeds": SEEDS, "starts_per_setting": m.SHOTS, "simultaneous_limit": LIMIT,
               "joint_counting_coverage": 0.99, "frequency": primary["frequency_settings"]["Z"], "levels": {}}
    counts = {"axes": ["x", "y", "z"], "delay_words": list(range(m.T)),
              "joint_indices": ["receiver sector", "source sector", "delay", "axis", "outcome"],
              "outcomes": ["AB+ bright", "AB+ dark", "AB- bright", "AB- dark", "wrong mark"],
              "clamp_indices": ["receiver sector", "axis", "booked turn", "outcome"],
              "clamp_outcomes": ["bright", "dark", "wrong sector"], "levels": {}}
    for level, row in primary["survey"].items():
        address, port = row["closest"]
        cell = next(c for c in stock["cells"] if c["level"] == int(level) and c["cell"] == address)
        banks = []
        for idx, rng in enumerate(stations):
            b = m.bisector(np.asarray(held[level][idx]["orientation_counts"]))
            banks.append(acquisitions(cell, port, row["receiver"], b, rng))
        counts["levels"][level] = banks
        summary["levels"][level] = {"address": address, "port": port, "receiver": row["receiver"],
                                    "spectator": banks[0]["spectator"],
                                    "labs": [reads(bank, summary["frequency"]) for bank in banks]}
    return summary, counts
