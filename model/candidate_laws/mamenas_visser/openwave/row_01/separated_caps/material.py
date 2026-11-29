"""Read two regional force balances together on the material that drives the Coulomb meter."""
import math

import numpy as np
from scipy.sparse import coo_matrix
from scipy.stats import beta

from model.executable_model import cell
from ...observer_metrology.charge.balance import ROTOR, kick_probabilities
from ...row_02.acquisition import histogram
from ...row_20.comparison_green.instrument import one_contact

SHOTS = 2**30
STEPS = 512
BINS = np.rint(np.fft.fftfreq(ROTOR)*ROTOR).astype(int)


def transport(seams, reset):
    """Column transition matrix on the twelve publicly read sector labels."""
    words = np.arange(2**12)
    rows, cols, weights = [], [], []
    for a, b in seams:
        tags = 2*((words >> a) & 1) + ((words >> b) & 1)
        for initial in range(4):
            source = words[tags == initial]
            entry = one_contact((a, b), initial//2, initial%2, "retained")
            if reset and initial in (1, 2):
                # Keep both native SWAP signs and both one-site marginals. Independent
                # returned sectors have four equally likely words for either sign.
                entry = np.tile(entry.sum(axis=1)[:, None]/4, (1, 4))
            for target, p in enumerate(entry.sum(axis=0)):
                if p > 0:
                    dest = source ^ ((((target//2) ^ (initial//2)) << a)
                                     + (((target%2) ^ (initial%2)) << b))
                    rows.append(dest)
                    cols.append(source)
                    weights.append(np.full(len(source), p / len(seams)))
    return coo_matrix((np.concatenate(weights), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(4096,4096)).tocsr()


def terminal_populations():
    seams = cell().seams
    start = np.zeros((4096, 2))
    start[1, 0] = 1.
    start[4094, 1] = 1.
    panels = {}
    for rule, reset in (("retained", False), ("independent", True)):
        update = transport(seams, reset)
        if np.max(abs(np.asarray(update.sum(axis=0))-1)) > 1e-13:
            raise ValueError("comparison has an incomplete output law")
        p = start.copy()
        for _ in range(STEPS):
            p = update @ p
        panels[rule] = p
    return panels


def regions(vertices, distribution, hole):
    north = sum(1 << i for i, point in enumerate(vertices) if point @ vertices[0] > 0)
    south = 4095 ^ north
    result = {}
    for word in np.flatnonzero(distribution):
        marks = int(word) ^ (4095 if hole else 0)
        ab = tuple((marks & mask).bit_count() for mask in (north, south))
        result[ab] = result.get(ab, 0.) + distribution[word]
    return result


def joint_meter(rng, populations, gain):
    probs = sum(p*np.outer(kick_probabilities(0, gain*a), kick_probabilities(0, gain*b))
                for (a, b), p in populations.items())
    measured = np.array(histogram(rng, probs, SHOTS)["draws"])
    # Store every populated output; both axes and the zero-default encoding are declared.
    counts = [[int(BINS[i]), int(BINS[j]), int(measured[i, j])]
              for i, j in zip(*np.nonzero(measured), strict=True)]
    return counts


def cp(count):
    alpha = .01/2048
    return [float(beta.ppf(alpha, count, SHOTS-count+1)) if count else 0.,
            float(beta.isf(alpha, count+1, SHOTS-count)) if count < SHOTS else 1.]


def face_visibility(rng, faces, word):
    """Real-standard cyclic output; a mixed-sector face gives fair signs in both quadratures."""
    rows = []
    eps = math.sqrt(2*math.log(4*1024/.01)/SHOTS)
    for a, b, c in faces:
        tags = [(word >> i) & 1 for i in (a, b, c)]
        # Native post-read stocks are the standard basis ray of the recorded sector.
        x, y, z = (np.eye(6)[3*t] for t in tags)
        amplitude = np.vdot(x,y)*np.vdot(y,z)*np.vdot(z,x)
        xy = [histogram(rng, [(1+t)/2, (1-t)/2], SHOTS)["draws"]
              for t in (amplitude.real, amplitude.imag)]
        measured = complex(*((plus-minus)/SHOTS for plus, minus in xy))
        radius = math.sqrt(2)*eps
        rows.append({"face":[a,b,c], "XY":xy,
                     "visibility_99":[max(0., abs(measured)-radius), min(1., abs(measured)+radius)]})
    return rows


def acquire(seed, vertices, faces, panels):
    rng = np.random.default_rng(seed)
    meters, summary = {}, {}
    for rule, p in panels.items():
        for side, hole in (("mark", False), ("hole", True)):
            populations = regions(vertices, p[:, int(hole)], hole)
            for sign in (1, -1):
                gain = 2*sign*(-1 if hole else 1)
                key = f"{rule}_{side}_{sign}"
                records = joint_meter(rng, populations, gain)
                meters[key] = records
                keep, halves = 0, 0
                means = np.zeros(2)
                for i, j, n in records:
                    keep += n*int((i,j) in ((gain,0),(0,gain)))
                    halves += n*int((i,j) == (gain//2, gain//2))
                    means += n*np.array([i,j])/(SHOTS*gain)
                summary[key] = {"one_whole_in_one_region":keep, "probability_99":cp(keep),
                                "both_half":halves, "both_half_probability_99":cp(halves),
                                "mean_fractions":means.tolist()}
    for key, source, gain in (("single_standard", {(1,0):1.}, 2),
                              ("two_half_strength_standards", {(1,1):1.}, 1),
                              ("field_cut", {(1,1):1.}, 0)):
        meters[key] = joint_meter(rng, source, gain)
    checks = {}
    for label, hole in (("mark",False), ("hole",True)):
        word = int(rng.choice(4096, p=panels["retained"][:,int(hole)]/panels["retained"][:,int(hole)].sum()))
        for step, value in (("launch", 4094 if hole else 1), ("returned", word)):
            checks[f"{label}_{step}"] = {"word":value, "faces":face_visibility(rng, faces, value)}
    checks["uniform"] = {"word":0, "faces":face_visibility(rng, faces, 0)}
    for value in checks.values():
        failed = [r["face"] for r in value["faces"] if r["visibility_99"][0] == 0.]
        value["unresolved_faces"] = failed
    return {"seed":seed, "trials_per_setting":SHOTS, "rotor_bins":BINS.tolist(),
            "counts_missing_bins_are_zero":meters, "winding_visibility":checks, "summary":summary}
