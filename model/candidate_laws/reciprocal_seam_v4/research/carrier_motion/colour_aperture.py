"""Terminal colour tests at two fixed receivers on one registered release path.

A detector returns one of two polarities or silence. The receiver keeps
only that ternary answer at one matched write. The simulations draw
compressed counts from the complete terminal probability law.
"""

import json
from functools import cache
from itertools import combinations, pairwise
from math import sqrt

import numpy as np

from ... import charts
from ...dynamics import Sector
from . import ends, pulse_source, reply_chart
from . import reply_pulse as rp
from . import slice as survey
from .registration import digest

SAMPLES = 2**22
SEED = 202612155
WRITE = 44
THRESHOLD = 250  # in 10^-7 units
ERROR = 100  # fixed additive error allowed at the detector
PATH = rp.NAMES
APERTURE = (3, 5)  # D,F
PROJECT = np.array([[1, 0], [1 / sqrt(2), 1 / sqrt(2)], [1 / sqrt(2), -1j / sqrt(2)]])


@cache
def frame():
    # P and Q are two adjacent slow-band ports. Their common kernel is
    # the background. Rephasing either vector does not change a reading.
    p, q = charts.booked_generators()[:2, :3, :3]
    t = float(np.trace(p @ q).real)
    a = np.linalg.eigh(p)[1][:, -1]
    b = (q @ a - t * a) / sqrt(t * (1 - t))
    dark = np.linalg.eigh(p + q)[1][:, 0]
    basis = np.column_stack([a, b, dark])
    assert abs(basis.conj().T @ basis - np.eye(3)).max() < 1e-12
    return basis, 2 * sqrt(t * (1 - t))


def turn(port, theta):
    u = charts.pulse(port, float(theta))[:3, :3]
    basis = frame()[0]
    assert abs(u @ basis[:, 2] - basis[:, 2]).max() < 1e-12
    return basis[:, :2].conj().T @ u @ basis[:, :2]


def prepare_ray(u, start=0):
    # Q sets the modulus of the other component. P sets its phase
    # relative to the first. Only the inputs listed below use start=0
    # when the second modulus exceeds 1/sqrt(2).
    fraction = abs(u[1 - start]) / frame()[1]
    assert fraction < 1
    q = turn(1, 2 * np.arcsin(fraction))
    v = q[:, start]
    shift = np.angle(u[0] * v[1] * np.conj(u[1] * v[0]))
    out = turn(0, shift) @ q
    assert abs(abs(np.vdot(out[:, start], u)) - 1) < 1e-12
    return out


def analyzer(u):
    start = int(abs(u[1]) > abs(u[0]))
    value = prepare_ray(u, start).conj().T
    return value[[start, 1 - start]]


def initial_branches(first, site=4):
    # Before the measured release use one layer on E2. A booked pulse
    # word on F sends its marked answer to -i times the second colour,
    # leaving the background fixed. The launch phase is common.
    q = turn(1, 2 * np.arcsin(1 / (sqrt(2) * frame()[1])))
    swap = q.conj().T @ turn(0, np.pi) @ q
    pulse = swap @ turn(0, -np.pi / 2 - np.angle(swap[1, 0]))
    assert abs(pulse[:, 0] - np.array([0, -1j])).max() < 1e-12
    coeff = np.array([first[site], first[site + 1] * pulse[1, 0]])
    assert abs(coeff[0] - coeff[1]) < 1e-12
    return coeff


def header():
    board = reply_chart.board()
    assert board.meta["manifest_sha256"] == survey.MANIFEST
    plant, priority = pulse_source.registered_tree(board)
    ids = np.searchsorted(board.names, PATH)
    flux = pulse_source.forward(board, ids)[:, :, WRITE - 1]
    grid = np.rint(rp.GRID * flux).astype(int)
    assert np.min(grid) > THRESHOLD + ERROR + 1 and ERROR < THRESHOLD
    # Another terminal choice, tested on the very same registered sources.
    metadata = {
        "release": board.meta["release"],
        "run": board.meta["run"],
        "manifest_sha256": survey.MANIFEST,
        "chart_sha256": digest(reply_chart.META),
        "holders_A_to_G": list(PATH),
        "priority": priority,
        "write": WRITE,
        "grid": rp.GRID,
        "threshold": THRESHOLD,
        "allowed_error": ERROR,
        "positive_calibration": grid.tolist(),
        "copies_per_setting": SAMPLES,
        "seed": SEED,
    }
    return board, plant, ids, grid, metadata


def free(plant, site, colour, length, path=PATH):
    """One independent colour sector. The external readings remain common."""
    labels = {x: (colour if i == site else 1) for i, x in enumerate(path)}
    s = Sector(plant.edges, labels, [0] * len(plant.edges))
    assert s.layers == plant.layers and s.exterior == plant.exterior
    assert not np.any(np.asarray(s.fluxes))
    index = [
        next(i for i, w in enumerate(s.words) if w[s.owners.index(x)] == colour)
        for x in path
    ]
    return np.array([s.evolve(n)[index] for n in range(length + 1)])


def gradients(board, ids, bank):
    # Only reciprocal step reports. No source position, sharp pilot
    # response table, stop number or release probability enters a step.
    cal = ends.calibration()[bank]
    u, v, w = cal
    ax = np.stack([u + v - 2 * w, u - v])
    ax /= np.linalg.norm(ax, axis=1)[:, None]
    step = (cal @ ax.T) @ np.array([1, 1j])
    d = board.data
    out = []
    for a, b in pairwise(ids):
        s = int(np.flatnonzero((d["peers"][a] == b) & d["active"][a]).item())
        back = d["back"][a, s]
        left, right = int(d["ports"][a, s]), int(d["ports"][b, back])
        sign = 1 if left in ends.EVEN else -1
        p, q = (left, right) if sign == 1 else (right, left)
        assert ends.EVEN.index(p) == ends.ODD.index(q)
        out.append(sign * step[(ends.EVEN.index(p), ends.ODD.index(q))[bank]])
    return np.array(out) / abs(out[4])


def tap(board, ids, bank):
    # The two ends calibrate independently. E is the reference.
    diff = gradients(board, ids, bank)
    local = np.zeros(7, dtype=complex)
    for i in range(4, 6):
        local[i + 1] = local[i] + diff[i]
    for i in reversed(range(4)):
        local[i] = local[i + 1] - diff[i]
    z = (1j if bank else 1) * (local - (1.25 if bank else 1.5))
    scale = (7, 8)[bank]
    tag = np.column_stack([z, np.ones(7)]) / sqrt(scale)
    # A fixed local terminal rotation of the marked colour and a
    # classical acceptance probability independent of analyzer setting.
    rate = np.sum(abs(tag) ** 2, axis=1)
    assert rate.min() > 0 and rate.max() < 1
    rotate = np.stack(
        [prepare_ray(t / sqrt(g)) for t, g in zip(tag, rate, strict=True)]
    )
    assert np.max(abs(rotate.conj().transpose(0, 2, 1) @ rotate - np.eye(2))) < 1e-12
    return rotate, rate


def prepare(board, plant, ids, mode):
    # The two columns are private colours 2 and 3 above background 1.
    if mode == "sharp":
        first = np.eye(7)
    else:
        first = free(plant, 4, 2, 10)
    if mode in ("pilot", "sharp"):
        waves = np.stack([first, np.zeros_like(first)], axis=2)
        stops = list(range(1, 7)) if mode == "pilot" else list(range(7))
        panels = []
        for bank in (0, 1):
            u, rate = tap(board, ids, bank)
            rot = np.einsum("xij,nxj->nxi", u, waves[stops])
            panels.append((rot, rate))
        return stops, panels
    assert mode == "free"
    # One mark with equal coherent launch alternatives E2 and F3.
    # No tag map, attenuation or other local direction enters the release.
    second = free(plant, 5, 3, 10)
    stops = list(range(2, 11))
    waves = np.stack([first, second], axis=2)[stops] * initial_branches(first[1])
    mask = np.isin(np.arange(7), APERTURE).astype(float)
    # Independent phase conventions. The second team reads the complement.
    return stops, [(waves, mask), (waves * np.array([1j, 1]), 1 - mask)]


def rates(panel, grid, bank, k, u):
    wave, tap_rates = panel
    measured = (analyzer(u) @ wave[k].T).T
    weights = abs(measured) ** 2 * tap_rates[:, None]
    # The terminal bit reverses the sign of the same prepared field.
    reading = grid[:, bank, None] * np.array([1, -1])
    p = weights[reading > THRESHOLD].sum()
    q = weights[reading < -THRESHOLD].sum()
    assert p >= 0 and q >= 0 and p + q <= 1 + 1e-12
    return np.array([p, q, max(0, 1 - p - q)])


def draw(gen, rates):
    # Digitize the generator probabilities at 10^-10. The error allowance
    # in the reader includes this grid. Keep every silent trial.
    p, q = np.rint(rates[:2] * 10**10).astype(int)
    q = min(q, 10**10 - p)
    population = np.array([p, q, 10**10 - p - q]) / 10**10
    assert np.max(abs(rates - population)) <= 1.1e-10
    return gen.multinomial(SAMPLES, population).tolist()


def record(panel, grid, bank, k, u, gen):
    return draw(gen, rates(panel, grid, bank, k, u))


def trained(mode, bank, counts):
    # The only input to the analyzer choice is the common ternary counts.
    row = np.array(counts)[..., :2] / SAMPLES
    if bank and mode == "free":
        row = 0.5 - row
    a, b = row[:, 0, 0], row[:, 0, 1]
    z = ((row[:, 1, 0] - row[:, 1, 1]) + 1j * (row[:, 2, 0] - row[:, 2, 1])) / 2
    k = np.zeros((len(a), 2, 2), complex)
    k[:, 0, 0], k[:, 1, 1], k[:, 0, 1], k[:, 1, 0] = a, b, z, z.conj()
    return k


def maximize(a, b):
    da, db = np.linalg.det(a).real, np.linalg.det(b).real
    assert min(da, db) > 0
    target = a * sqrt(db) - b * sqrt(da)
    _, vectors = np.linalg.eigh(target)
    return vectors[:, 1]


def projective_counts(panel, grid, bank, gen):
    return [
        [record(panel, grid, bank, k, u, gen) for u in PROJECT]
        for k in range(len(panel[0]))
    ]


def masked(panel, grid, bank, gen):
    # A hidden launch with the same two intensities. The extra random
    # sign and the phase affect only the interference of the colours.
    wave, mask = panel
    tag = (3 + 4j) / 5
    mixed = [(wave * np.array([sign * tag, 1]), mask) for sign in (1, -1)]
    trials = []
    for n in range(len(wave)):
        tests = []
        for u in PROJECT:
            p, q = (rates(item, grid, bank, n, u) for item in mixed)
            tests.append(draw(gen, (13 * p + 3 * q) / 16))
        trials.append(tests)
    return trials


def run():
    board, plant, ids, grid, rec = header()
    for index, mode in enumerate(("sharp", "pilot", "free")):
        stops, panels = prepare(board, plant, ids, mode)
        teams = []
        for bank, panel in enumerate(panels):
            gen = np.random.default_rng(SEED + 10 * index + bank)
            counts = projective_counts(panel, grid, bank, gen)
            row = {"receiver": rp.CENTRES[bank], "training": counts}
            if mode != "sharp":
                trained_panel = trained(mode, bank, counts)
                pairs = []
                for a, b in combinations(range(len(stops)), 2):
                    # Fit ONE common setting on independent calibration
                    # copies, then take completely fresh comparisons.
                    u = maximize(trained_panel[a], trained_panel[b])
                    pairs.append(
                        [
                            stops[a],
                            stops[b],
                            record(panel, grid, bank, a, u, gen),
                            record(panel, grid, bank, b, u, gen),
                        ]
                    )
                row["pairs"] = pairs
            if mode == "free":
                row["unknown"] = masked(panel, grid, bank, gen)
            teams.append(row)
        rec[mode] = {"stops": stops, "teams": teams}
    return rec


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
