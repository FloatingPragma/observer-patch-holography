"""Source-switched internal clocks on Bernhard's surveyed Level 13 aperture."""
from collections import deque
from functools import lru_cache

import numpy as np
from scipy.linalg import null_space
from scipy.stats import binom

from model.executable_model.carrier import CELL_SEAMS
from .clock_sources import require

SHOTS = 262144
TIMES = np.arange(65)/4
MODES = ("exchange", "positive", "negative", "scalar")
STRENGTH = .125
POINTER_SCALE = 2**32
UNIFORM_SCALE = 2**52
LEVELS = np.array([(5-np.sqrt(5))/2, (5+np.sqrt(5))/2])
EDGES = tuple(sorted(tuple(sorted(e)) for e in CELL_SEAMS))
H = np.zeros((12, 12))
for left, right in EDGES:
    H[left,left] += .5
    H[right,right] += .5
    H[left,right] -= .5
    H[right,left] -= .5


@lru_cache(maxsize=32)
def modes(mouths):
    """Project the actual interior port onto each one-dimensional dark energy space."""
    states = []
    for energy in LEVELS:
        equations = np.vstack([H-energy*np.eye(12), np.eye(12)[list(mouths)]])
        kernel = null_space(equations)
        require(kernel.shape == (12,1), "Selected clock lacks its two dark lines")
        ket = kernel[:,0] * np.sign(kernel[4,0])
        require(ket[4] > .1 and np.max(abs(ket[list(mouths)])) < 1e-13, "Wrong interior clock port")
        states.append(ket)
    return np.array(states)


def stations(aperture):
    """Choose near and far clock homes by enrolled hop count, breaking ties by address."""
    graph = {int(x): [] for x in aperture["frames"]}
    for x, _, y, _, at_x, at_y in aperture["links"]:
        if at_x and at_y:
            graph[x].append(y)
            graph[y].append(x)
    clocks = sorted(map(int, aperture["calibration_intervals"]))
    for s in clocks:
        distances, queue = {s:0}, deque([s])
        while queue:
            x = queue.popleft()
            for y in graph[x]:
                if y not in distances:
                    distances[y] = distances[x]+1
                    queue.append(y)
        others = [(distances[y],y) for y in clocks if y != s and y in distances]
        near = min(others)
        far = min(others, key=lambda a: (-a[0], a[1]))
        require(near[0] < far[0], "Source lacks two resolved radial comparisons")
        yield s, (near, far)


def clock_law(source, clock, distance, setting):
    """Propagate the physical twelve-port detector under the conditional two-stock generator."""
    energy = float(source @ H @ source)
    operator = H.copy()
    if setting in ("positive", "negative"):
        sign = 1 if setting == "positive" else -1
        operator += sign*STRENGTH*energy*H/distance
    elif setting == "scalar":
        # Symmetric comparison V = g(h_source N_clock + N_source h_clock)/d.
        # Both homes carry exactly one down tag.
        operator += STRENGTH*(energy*np.eye(12) + H)/distance
    else:
        require(setting == "exchange", "Unknown source interaction")
    spectrum, vectors = np.linalg.eigh(operator)
    propagator = (np.exp(-1j*TIMES[:,None]*spectrum) * vectors[4,:]) @ vectors.T
    low, high = (propagator @ clock.T).T
    phases = np.array([1., -1., 1j, -1j])
    coherent = abs(low[:,None] + phases*high[:,None])**2 / 2
    mixture = (abs(low)**2 + abs(high)**2)/2
    return np.column_stack((coherent, mixture))


def binary_counts(rng, probabilities):
    """Draw each binomial bank from a fixed-width, open-interval uniform variate."""
    law = np.rint(np.asarray(probabilities)*POINTER_SCALE)/POINTER_SCALE
    require(np.min(law) >= 0 and np.max(law) <= 1, "Invalid binary clock threshold")
    bits = rng.bit_generator.random_raw(law.shape) >> np.uint64(12)
    uniform = (bits.astype(np.float64) + .5)/UNIFORM_SCALE
    return binom.ppf(uniform, SHOTS, law).astype(np.uint32)


def acquire(aperture):
    schedule = list(stations(aperture))
    clock = np.empty((len(schedule), 2, 2, len(MODES), len(TIMES), 5), dtype=np.uint32)
    source_energy = np.empty((len(schedule), 2, len(EDGES)), dtype=np.uint32)
    frames = aperture["frames"]
    for i, (s, probes) in enumerate(schedule):
        for level, source in enumerate(modes(tuple(frames[str(s)]))):
            costs = np.array([abs(source[a]-source[b])**2/2 for a,b in EDGES])
            rng = np.random.default_rng(np.random.SeedSequence([20261202, 2601, s, level]))
            source_energy[i,level] = binary_counts(rng, costs)
            for j, (distance, x) in enumerate(probes):
                probe = modes(tuple(frames[str(x)]))
                for k, setting in enumerate(MODES):
                    rng = np.random.default_rng(np.random.SeedSequence([20261202, 2602, s, x, level, k]))
                    law = clock_law(source, probe, distance, setting)
                    clock[i,j,level,k] = binary_counts(rng, law)
    return {"schedule": np.array([[s,*probes[0],*probes[1]] for s,probes in schedule], dtype=np.int64),
            "clock": clock, "source_energy": source_energy}
