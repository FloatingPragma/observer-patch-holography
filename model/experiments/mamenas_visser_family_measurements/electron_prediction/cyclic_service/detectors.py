"""Native analyzer, coherent return port, and charge-neutral pair receiver. No physical masses."""

from itertools import product
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.spatial.transform import Rotation
from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import rotations

EDGE = (0, 1)
STOCK = 2**38
SIZE = 256
COUPLING = 0.04
CUTS = (96, 192)
PAIR_SHOTS = 2**20
EDGE_CUT = 0.12
OMEGA = (np.arange(SIZE) + 0.5) / SIZE
FOURIER = np.exp(-2j * np.pi * np.outer(np.arange(3), np.arange(3)) / 3) / np.sqrt(3)


def sphere_sources(census):
    sources = {}
    for level in ("12", "13"):
        counts = np.asarray(census["levels"][level]["minority_port_histories"])[
            1, :, :, 0
        ].sum(axis=1)
        total = int(counts.sum())

        def rate(t):
            a, b = counts[t[5]] / total, (counts[t[0]] + counts[t[1]]) / total
            return a + b - 2 * a * b

        grid = [rate(t) for t in rotations()]
        sources["L" + level] = {
            "counts": counts.tolist(),
            "phase": rate(list(range(12))),
            "common_rotation_range": [min(grid), max(grid)],
        }
    # Act on each independent singleton draw with its own uniformly chosen proper chart.
    action = np.asarray(rotations())
    if not np.all(
        [
            np.bincount(action[:, i], minlength=12).tolist() == [5] * 12
            for i in range(12)
        ]
    ):
        raise ValueError("The chart randomizer failed to act transitively")
    a, b = 1 / 12, 2 / 12
    sources["independent_charts"] = {"phase": a + b - 2 * a * b, "charts": len(action)}
    return sources


def book(target_s, rng):
    minus = int(rng.binomial(STOCK, target_s**2 / 4))
    return {
        "shots": STOCK,
        "minus_aa_bb_ab": [0, 0, minus],
        "contrast": np.sqrt(4 * minus / STOCK),
    }


def gate(s):
    return mv.seam_kraus(EDGE, s)[0][:3, :3].real


def angle(s):
    return Rotation.from_matrix(gate(s)).magnitude()


def selector(target_phi, rng):
    s = brentq(lambda v: angle(v) - target_phi, 0, np.sqrt(2.0))
    stock = book(s, rng)
    u = gate(stock["contrast"])
    axis = Rotation.from_matrix(u).as_rotvec()
    axis /= np.linalg.norm(axis)
    v, w = mv.port_vectors()[0][list(EDGE)]
    x = (w - v) / np.linalg.norm(w - v)
    y = np.cross(axis, x)
    # Fix physical handedness and Fourier addresses before reading any line.
    circ = (x - 1j * y) / np.sqrt(2)
    frame = np.column_stack([axis, circ, circ.conj()])
    input_stock = frame @ np.array([1 / np.sqrt(2), 0.5, 0.5])
    amplitudes = (frame @ FOURIER).conj().T @ u @ input_stock
    if abs(np.vdot(amplitudes, amplitudes) - 1) > 1e-12:
        raise ValueError("Incomplete native analyzer")
    return amplitudes, stock


def returns(amplitudes, service, routed=True):
    """One common active path; compare the returning address with the launch address."""
    unit = np.eye(3)
    projector = np.outer(amplitudes, amplitudes.conj())
    mixer = (
        np.kron(projector, service) + np.kron(unit - projector, unit)
        if routed
        else np.kron(unit, service)
    )
    blocks = mixer.reshape(3, 3, 3, 3)
    axial = Rotation.from_matrix(service).as_rotvec()
    axis = axial / np.linalg.norm(axial)
    _, vec = np.linalg.eigh(1j * mv.hat(axis))
    # Positive energy has negative phase. The companion is its complex conjugate.
    circular = vec[:, 2]
    z = np.array([np.vdot(circular, blocks[j, :, j, :] @ circular) for j in range(3)])
    for j in range(3):
        if np.linalg.norm(blocks[j, :, j, :] @ axis - axis) > 2e-12:
            raise ValueError("The axial host does not return")
    return z


def bath(z, mesh, strength=COUPLING):
    """All three tags couple identically to every other tag with one neutral-pair continuum.

    A column is one initial charged tag. At each tick the actual same-address
    Kraus factor acts on the charged particle in both the cold and emitted sectors.
    Missing norm is the cumulative public refusal probability.
    """
    dt = 1 / mesh
    mix = np.ones((3, 3)) - np.eye(3)
    zero = np.zeros((3, 3))
    rotation = expm(-1j * dt * strength * np.block([[zero, mix], [mix, zero]]))
    free = np.exp(-1j * OMEGA * dt)
    vacuum = np.eye(3, dtype=complex)
    pairs = np.zeros((3, SIZE, 3), dtype=complex)
    histories = {}
    for tick in range(1, mesh * max(CUTS) + 1):
        vacuum *= z[:, None]
        pairs *= z[:, None, None] * free[None, :, None]
        bright = pairs.sum(axis=1) / np.sqrt(SIZE)
        both = rotation @ np.vstack([vacuum, bright])
        vacuum = both[:3]
        pairs += (both[3:] - bright)[:, None, :] / np.sqrt(SIZE)
        if tick in (mesh * CUTS[0], mesh * CUTS[1]):
            low = abs(pairs[:, OMEGA < 1 / 64, :]) ** 2
            high = abs(pairs[:, OMEGA >= 1 / 64, :]) ** 2
            channels = np.stack([abs(vacuum) ** 2, low.sum(axis=1), high.sum(axis=1)])
            flat = channels.reshape(9, 3).T
            refusal = 1 - flat.sum(axis=1)
            if min(refusal) < -2e-10:
                raise ValueError("Gain in the complete bath meter")
            histories[tick // mesh] = np.maximum(np.column_stack([flat, refusal]), 0)
    return histories


def daughter_reader(histories, rng):
    out = {}
    # Each raw row counts final charged tag, no pair / low pair / resolved pair, and refusals.
    radius = np.sqrt(np.log(2 * 8192 / 0.01) / (2 * PAIR_SHOTS))
    for time, panel in histories.items():
        draws = [rng.multinomial(PAIR_SHOTS, p / sum(p)).tolist() for p in panel]
        out[str(time)] = {
            "counts": draws,
            "resolved_edges": [
                [i, j]
                for i, j in product(range(3), repeat=2)
                if i != j and draws[i][6 + j] / PAIR_SHOTS - radius > EDGE_CUT
            ],
        }
    edges = set.intersection(
        *(set(map(tuple, cut["resolved_edges"])) for cut in out.values())
    )
    degree = [sum(i == p for i, j in edges) for p in range(3)]
    if sorted(degree) == [0, 1, 2]:
        roles = [degree.index(n) for n in (0, 1, 2)]
        if {(roles[1], roles[0]), (roles[2], roles[0]), (roles[2], roles[1])} != edges:
            roles = None
    else:
        roles = None
    return {
        "banks": out,
        "decision_radius": radius,
        "edge_cut": EDGE_CUT,
        "role_by_outdegree": roles,
    }
