"""What reaches the second signed reader after a free two-face wait?"""

from fractions import Fraction
from itertools import combinations
import json
from math import log, sqrt

import numpy as np
from scipy.special import ndtr

from ...row_11.echo.registration import register as reg
from .path_clock import H, HERE, KAPPA, axes, checked

ECHO = HERE.parents[1] / "row_11/echo"
TOURS = "3d1bae4a3eca3ca3f2daca4d1f2d944e58bc2b5a3fd79dcfc66c4f71e1e13ba2"
HAND = "da433b4a8311f481e63527e5a7fbe47c04f51a91f36493e613d3ac0d92433b44"
PASSIVE = "62c66e42c61ecb962089fcd302e736e7068361d79da18dd9a10d5243fc63db65"
PILOTS = "9075ea34ce85d4c66b816b21c780205338b10e2065d9c7fa2b32ec84a4a5e09e"
SHOTS = 2**22
SEED = reg.SEED + 1
WAITS = (0, 1, 3, 36, -36)  # Negative sign selects the inverse update control.
TAGS = reg.W**(-np.outer(reg.IDX, reg.IDX)) / sqrt(3)


def source():
    """Orient both stations by the booked exchanges and the signed reference circuits."""
    d = checked(ECHO / "tours.json", TOURS)
    hand = checked(ECHO / "hand.json", HAND)
    passive = checked(ECHO / "passive.json", PASSIVE)
    pilots = checked(ECHO / "registration/readings.json", PILOTS)
    manifest = checked(HERE.parents[2] / "runs/level202-r7904/manifest.json", d["manifest_sha256"])
    if (manifest["run"], manifest["release"]) != (d["run"], d["release"]):
        raise ValueError("Wrong release")
    for record in (hand, passive, pilots):
        if record["tours_sha256"] != TOURS or record["manifest_sha256"] != d["manifest_sha256"]:
            raise ValueError("Mismatched tour")
    data, words = d["checks"]["charged"], d["words"]
    left = [r["base"] for r in data]
    right = [data[(j-1) % 3]["after_cycle_and_delivery"] for j in range(3)]
    r = reg.compare(left, d, words["cycle"], left)
    s = reg.compare(right, d, words["receiver_cycle"], right)
    delivery = reg.compare(left, d, words["deliver"], right)
    reg.check(delivery, reg.I)
    reg.check(r, reg.I[:, [1, 2, 0]])
    reg.check(s @ delivery, delivery @ r)
    fields = np.array([row["field"] for row in left+right])
    reg.check(fields, hand["native"]["arms"]["charged"]["fields"])
    changes = data[0]["changes"]
    a, b, neutral = (np.array(changes[key][0]) for key in ("A", "B", "B_neutral_reference"))
    boundary = np.column_stack((a/3, b/4))
    reg.check(boundary.T @ boundary, [[6, -1], [-1, 6]])
    angles = [Fraction(int(a @ v), 54) for v in (b, neutral)]
    if list(map(str, angles)) != pilots["angles"] or pilots["component_id"] != reg.SEED:
        raise ValueError("Wrong registration")
    operators = [reg.operators(cycle, angle) for cycle, angle in zip((r, s), angles, strict=True)]
    probabilities = np.array([reg.pilot(angle) for angle in angles])
    reg.check(probabilities, pilots["probabilities"])
    return d, passive, fields, boundary, operators, delivery, probabilities, pilots


def spectrum(boundary, fields):
    """Three ladders common to each label, in the zero extra linear phase convention."""
    axis, theta, omega = axes(boundary)
    transverse = fields @ axis
    residual = fields - transverse @ axis.T
    ground = np.sum(residual**2, axis=1) / (2*KAPPA)
    a = transverse / np.sqrt(2*KAPPA*omega)
    return ground, a, theta


def wait(ground, a, theta, n):
    """Matched amplitudes and unresolved overlaps K[i,j] = <out j | out i>."""
    turn = np.exp(-1j*n*theta)
    matched = np.exp(-1j*n*H*ground + a**2 @ (turn-1))
    gram = np.outer(matched, matched.conj()) * np.exp(2*(a*(1-turn.real)) @ a.T)
    return matched, gram


def detector(boundary, fields, records, rng, radius):
    """Read the common link separately on localized copies, without the tag apparatus."""
    axis, theta, omega = axes(boundary)
    lam = (2*np.sin(theta/2)/H)**2
    variance = KAPPA/2 * (axis[0]**2 @ (lam/omega))
    readings = np.array([[float(Fraction(value)) for holder, value in
                          row["passive_holder_and_shared_flux"]] for row in records])
    reg.check(readings[:, 0], fields[:, 0])
    shift = readings[:, 1] - readings[:, 0]
    reg.check(shift, -H**2 * fields @ boundary @ boundary[0])
    # Classical overlap of the two residual Gaussian link densities bounds |K_ij|.
    overlap = np.exp(-(shift[:, None]-shift)**2/(8*variance))
    # A two-bin detector needs no assumed density when interpreting its counts.
    pairs = np.array(list(combinations(range(3), 2)))
    centres = shift[pairs]
    thresholds = centres.mean(axis=1, keepdims=True)
    hits = rng.binomial(SHOTS, ndtr((centres-thresholds)/sqrt(variance)))
    tv_min = np.maximum(0., abs(hits[:, 0]-hits[:, 1])/SHOTS-2*radius)
    upper = 1/3 + 2/9*np.sum(np.sqrt(1-tv_min**2))
    return dict(variance=variance, first_shift=shift, survival_ceiling=overlap.mean(),
                pairs=pairs, thresholds=thresholds[:, 0], above_counts=hits,
                binary_survival_upper=upper)


def joint(operators, delivery, gram, stage):
    """Sum every output of the field channel before fitting the two port records."""
    values, vectors = np.linalg.eigh(gram)
    if min(values) < -1e-12:
        raise ArithmeticError("Unphysical field overlap")
    diagonal = [np.diag(row) for row in (vectors*np.sqrt(values.clip(min=0))).T]
    bridge = [delivery @ x if stage == "source" else x @ delivery for x in diagonal]
    reg.check(sum(k.conj().T @ k for k in bridge), reg.I)
    return reg.joint(*operators, bridge)


def transition(gram):
    """Full diagonal tag populations from position coherences, with no field selection."""
    return np.array([np.diag(TAGS.conj().T @ (gram*np.outer(v, v.conj())) @ TAGS).real
                     for v in TAGS.T])

def sample(j, amplitudes, rng, wires, pilots, radius):
    """Three shift scores from noisy pilots. Separate matched Ramsey copies per tag."""
    counts = rng.multinomial(SHOTS, j[np.ix_(*wires)].ravel()).reshape(3, 3)
    scores = [reg.score(*pilots, counts/SHOTS, np.roll(reg.I, k, axis=1), radius, radius)
              for k in range(3)]
    plus = np.column_stack((amplitudes.real, amplitudes.imag))
    hits = rng.binomial(SHOTS, ((1+plus)/2).clip(0, 1))
    return dict(raw_joint_counts=counts, shifts=scores, ramsey_plus_counts=hits,
                estimated_quadratures=2*hits/SHOTS-1)


def report():
    d, passive, fields, c, operators, delivery, probabilities, calibration = source()
    rng = np.random.default_rng(SEED)
    wires = calibration["cable_orders"]
    counts = np.array([rng.multinomial(SHOTS, p[w]) for p, w in
                       zip(probabilities, wires, strict=True)])
    pilots = counts/SHOTS
    # Six bypass and twelve link proportions, three shifts and six Ramsey ports per panel.
    alpha = .01
    radius = sqrt(log(2*(6+12+2*len(WAITS)*9)/alpha)/(2*SHOTS))
    if np.min(np.diff(np.sort(pilots))) <= 2*radius:
        raise ArithmeticError("Unresolved pilot order")

    stations = {}
    for start, stage in ((0, "source"), (1, "receiver")):
        rows = passive["passive"][3*start:3*start+3]
        owners = d["owners"][start:6:2]
        reg.check([row["holder"] for row in rows], owners)
        f = fields[3*start:3*start+3]
        ground, a, theta = spectrum(c, f)
        link = detector(c, f, rows, rng, radius)
        panels = {}
        for n in WAITS:
            matched, gram = wait(ground, a, theta, n)
            amplitudes = np.diag(TAGS.conj().T @ np.diag(matched) @ TAGS)
            table = joint(operators, delivery, gram, stage)
            _, _, recovered = reg.recover(*probabilities, table)
            reg.check(3*recovered, transition(gram))
            if n == 1 and np.max(np.diag(3*recovered)) > link["survival_ceiling"]+1e-12:
                raise ArithmeticError("Common link contradicts recovered survival")
            panels[str(n)] = dict(joint=table, conditional=3*recovered,
                                  matched_by_tag=np.column_stack((amplitudes.real, amplitudes.imag)),
                                  **sample(table, amplitudes, rng, wires, pilots, radius))
        stations[stage] = dict(
            offsets=owners, common_link=link, ground_energy=ground, mode_energy=theta/H,
            poisson_means=a**2, no_quantum_weights=np.exp(-np.sum(a**2, axis=1))/3,
            mean_energy_by_tag=abs(TAGS.T)**2 @ (ground + a**2 @ (theta/H)),
            panels=panels)
    return reg.rounded(dict(
        release=d["release"], run=d["run"], manifest_sha256=d["manifest_sha256"],
        component_id=reg.SEED, tours_sha256=TOURS, hand_sha256=HAND, passive_sha256=PASSIVE,
        pilots_sha256=PILOTS, faces=passive["faces"], shared_link=passive["shared_link"],
        acquisition="Seeded trials on calculated replica probabilities. Negative panel uses inverse c4.",
        step=H, kappa=KAPPA, cycle_phase=calibration["angles"], seed=SEED, trials_per_setting=SHOTS,
        cable_orders=wires, raw_pilot_counts=counts, error_probability=alpha,
        frequency_radius=radius, quadrature_radius=2*radius, stations=stations))


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
