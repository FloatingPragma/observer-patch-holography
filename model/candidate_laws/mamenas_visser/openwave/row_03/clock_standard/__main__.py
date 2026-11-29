"""Read incremental material time from two unpolarized hands on held seam words."""
import math

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser.__main__ import overlap_records
from ...clock_readout import angle_read, run_cli, signed_error
from ...row_02.acquisition import histogram
from ..measure import SMALL

SEEDS = (380301, 380302)
SHOTS, BOOK_SHOTS, COMPARISONS = 2**30, 2**18, 8192
NEIGHBOURS = sorted(q if p == 0 else p for p, q in law.LABELLING if 0 in (p, q))
# (index in the sorted neighbour list, reverse the edge, polarized fraction of the partner)
WORDS = {
    "calibration": [(0, False, 0.25)],
    "change_material": [(0, False, 0.0), (0, False, 0.5), (0, False, 1.0)],
    "change_axis": [(1, False, 0.0), (2, True, 0.75), (3, False, 0.5), (4, True, 1.0)],
    "reverse_service": [(4, False, 0.25), (3, True, 1.0), (2, False, 0.0),
                        (1, True, 0.5), (0, True, 0.75)],
}
ARMS = ("first", "reference", "shifted", "half_speed")


def joint_law(unitary):
    # Trace over a stored maximally entangled qutrit: measuring its conjugate
    # projector prepares the matching spin projector on the released register.
    evolved = unitary @ SMALL @ unitary.conj().T
    joint = np.einsum("imab,jnba->ijmn", evolved, SMALL).real / 3
    return np.pad(joint, ((0, 0), (0, 0), (0, 0), (0, 1)))


def matrix_from_counts(counts):
    # Lab order is stored-reference axis, receiver axis, reference sign, receiver sign.
    n = np.asarray(counts)
    totals = n.sum(axis=(-1, -2))
    if n.min() < 0 or not (totals == SHOTS).all():
        raise ValueError("incomplete normalized spin record")
    return (1.5 * np.einsum("ijab,a,b->ji", n / SHOTS, [-1, 0, 1], [-1, 0, 1, 0]))


def relative_angle(current, previous):
    step = current @ previous.T
    sine = np.linalg.norm([step[2, 1] - step[1, 2], step[0, 2] - step[2, 0],
                           step[1, 0] - step[0, 1]]) / 2
    cosine = (np.trace(step) - 1) / 2
    # Each estimated rotation is within eta in Frobenius norm of the true SO(3).
    # The dot-product transfer errs by at most 2*eta+eta². The sine-vector and
    # trace errors are bounded by 1/sqrt(2) and sqrt(3)/2 times that quantity.
    eta = 3 * 1.5 * signed_error(SHOTS, COMPARISONS)
    radius = math.sqrt(1.25) * (2*eta + eta**2)
    length = math.hypot(sine, cosine)
    if length <= radius:
        raise ArithmeticError("turn angle unresolved")
    mid, err = math.atan2(sine, cosine), math.asin(radius / length)
    return [max(0.0, mid - err), min(math.pi, mid + err)]


def bypass(first, shifted, rng):
    # Coherent path control supplies two copies of the service with a definite
    # relative phase, an additional instrument beyond native sector readout.
    z = np.trace(first.conj().T @ shifted) / 3
    banks = {k: histogram(rng, [(1+t)/2, (1-t)/2, 0], SHOTS)
             for k, t in zip(("X", "Y"), (z.real, z.imag), strict=True)}
    return {"banks": banks, "phase_99": angle_read(banks, COMPARISONS)}


def word_acquisition(word, rng):
    turns = {k: np.eye(3, dtype=complex) for k in ARMS}
    prefixes, bookings = [], []
    for stop in range(len(word) + 1):
        readings = {}
        for name, u in turns.items():
            laws = joint_law(u)
            if name == "shifted" and np.max(abs(laws - joint_law(turns["first"]))) > 2e-13:
                raise ArithmeticError("a sector-wide phase leaked into a native outcome")
            readings[name] = [[histogram(rng, joint, SHOTS)["draws"] for joint in axis] for axis in laws]
        prefixes.append(readings)
        if stop == len(word):
            break
        index, reverse, fraction = word[stop]
        edge = (0, NEIGHBOURS[index])
        edge = edge[::-1] if reverse else edge
        sharp = np.diag([0, 0, 0, 1, 0, 0])
        source = (1-fraction)*law.SECTORS[1]/3 + fraction*sharp
        bank = overlap_records(law.SECTORS[0]/3, source, rng, BOOK_SHOTS)
        s = math.sqrt(bank["phi_estimate"])
        first, second = law.seam_kraus(edge, s)
        u, v = first[:3, :3], second[3:, 3:]
        first_vector = Rotation.from_matrix(u.real).as_rotvec()
        second_angle = np.linalg.norm(Rotation.from_matrix(v.real).as_rotvec())
        operations = {"first": u, "reference": v, "shifted": np.exp(0.5j * second_angle)*u,
                      "half_speed": Rotation.from_rotvec(first_vector / 2).as_matrix()}
        for arm in ARMS:
            turns[arm] = operations[arm] @ turns[arm]
        bookings.append({"edge": edge, "polarized_fraction": fraction, "swap": bank})
    totals = {}
    for k in ARMS:
        rotations = [matrix_from_counts(records[k]) for records in prefixes]
        intervals = [relative_angle(cur, prev) for cur, prev in zip(rotations[1:], rotations[:-1], strict=True)]
        totals[k] = np.sum(intervals, axis=0).tolist()
    return {"bookings": bookings, "spin_banks": prefixes, "elapsed_99": totals,
            "bypass": {k: bypass(turns["first"], turns[k], rng) for k in ("first", "shifted")}}


def overlap(left, right):
    return max(left[0], right[0]) <= min(left[1], right[1])


def run():
    """Replay two independent clock comparisons, including all native and changed-law outcomes."""
    labs, summary = [], []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        words = {k: word_acquisition(v, rng) for k, v in WORDS.items()}
        cal = words["calibration"]["elapsed_99"]
        ratio = [cal["first"][0]/cal["reference"][1], cal["first"][1]/cal["reference"][0]]
        measured = {}
        for k, result in words.items():
            if k == "calibration":
                continue
            observed = result["elapsed_99"]
            prediction = [r*t for r, t in zip(ratio, observed["reference"], strict=True)]
            offset = [0.5*t for t in observed["reference"]]
            if not all(overlap(observed[arm], prediction) for arm in ("first", "shifted")):
                raise ArithmeticError("held clock word disagrees with the calibration")
            if overlap(observed["half_speed"], prediction):
                raise ArithmeticError("the spin-pair receiver failed the half-rate control")
            if not overlap(result["bypass"]["shifted"]["phase_99"], offset):
                raise ArithmeticError("coherent bypass missed the sector-wide shift")
            result["held_first_forecast_99"] = prediction
            measured[k] = {"first": observed["first"], "predicted": prediction,
                           "coherent_shift": result["bypass"]["shifted"]["phase_99"]}
        summary.append({"seed": seed, "calibrated_rate_ratio": ratio, "held": measured})
        labs.append({"seed": seed, "words": words})
    return {"schema": "mv.openwave.03.held_material_time.v1", "law": law.NAME, "spin_shots": SHOTS,
            "simultaneous_comparisons": COMPARISONS, "labs": labs, "summary": summary}


if __name__ == "__main__":
    run_cli(__file__, run)
