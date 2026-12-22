"""Read addressed material transfers, complementary outcomes and two-pulse transitions."""

from itertools import combinations
import numpy as np

from model.experiments.mamenas_visser_family_measurements.electron_prediction.cyclic_service import (
    __main__ as prior,
    detectors as native,
)

SHOTS = 2**26
PILOTS = 2**32
TRIALS = 16384
SPACING = 1024
CADENCES = (0, 1, 64, 512)
BASIS = np.eye(3, dtype=complex)
PAIRS = tuple(combinations(range(3), 2))
TURNS = (0, 1, 2, 3, 4)
DELAY = np.pi / 256
RECHART = np.diag(np.exp(1j * np.array([0.0, np.pi / 3, -np.pi / 5])))


def radius(n):
    return np.sqrt(2 * np.log(2 * TRIALS / 0.01) / n)


def draw(rng, n, probabilities):
    p = np.asarray(probabilities, dtype=float)
    if np.min(p) < -1.0e-8 or abs(p.sum() - 1) > 1.0e-8:
        raise ArithmeticError("Incomplete detector")
    p = p.clip(0, 1).round(13)
    return rng.multinomial(n, p / p.sum())


def quadratures(a, b, rng, n=SHOTS):
    v, both = a * b.conjugate(), (abs(a) ** 2 + abs(b) ** 2) / 2
    counts = np.array(
        [
            draw(rng, n, [(both + x) / 2, (both - x) / 2, 1 - both])
            for x in (v.real, v.imag)
        ]
    )
    read = (counts[:, 0] - counts[:, 1]) / n
    return {"plus_minus_unmatched_XY": counts.tolist(), "amplitude": read.tolist()}


def amp(row):
    return complex(*row["amplitude"])


def enrolled():
    import json

    geometries = native.sphere_sources(json.loads(prior.CENSUS.read_bytes()))
    build = np.random.default_rng(prior.SEED)
    stocks = {n: native.book(np.sqrt(2.0) / n, build) for n in prior.MESHES}
    service = native.gate(stocks[64]["contrast"])
    axis = native.Rotation.from_matrix(service).as_rotvec()
    axis /= np.linalg.norm(axis)
    _, basis = np.linalg.eigh(1j * native.mv.hat(axis))
    circular = basis[:, 2]
    output = {}
    for key in ("L12", "L13"):
        vector, pilot = native.selector(geometries[key]["phase"], build)
        output[key] = (vector, service, circular, axis, pilot)
    return output


class Circuit:
    def __init__(self, a, service, circular, axis, *, delay=0.0, frame=None):
        frame = BASIS if frame is None else frame
        p = np.outer(frame @ a, (frame @ a).conjugate())
        self.gate = np.kron(p, np.exp(1j * delay) * service) + np.kron(BASIS - p, BASIS)
        self.embedding = {}
        for label, v in (("circle", circular), ("host", axis)):
            self.embedding[label] = np.kron(frame, v[:, None])
        if np.linalg.norm(self.gate.conj().T @ self.gate - np.eye(9)) > 1.0e-12:
            raise ArithmeticError("Service failed to be unitary")
        self.cache = {}

    def transfer(self, ticks, cadence, rail="circle"):
        if cadence and ticks % cadence:
            raise ValueError("Unfinished equality block")
        period = cadence if cadence else ticks
        key = (period, rail)
        if key not in self.cache:
            embed = self.embedding[rail]
            self.cache[key] = (
                embed.conj().T @ np.linalg.matrix_power(self.gate, period) @ embed
            )
        block = self.cache[key]
        return np.diag(np.diag(block) ** (ticks // cadence)) if cadence else block


def calibrate(a, u, rng):
    counts = draw(rng, PILOTS, abs(a) ** 2)
    p = np.diag(counts / PILOTS).astype(complex)
    banks = {}
    for i, j in PAIRS:
        rows = []
        for phase in (1, -1j):
            left = (BASIS[:, i] + phase * BASIS[:, j]) / np.sqrt(2)
            right = (BASIS[:, i] - phase * BASIS[:, j]) / np.sqrt(2)
            plus, minus = abs(np.vdot(left, a)) ** 2, abs(np.vdot(right, a)) ** 2
            rows.append(draw(rng, PILOTS, [plus, minus, 1 - plus - minus]).tolist())
        x, y = [(r[0] - r[1]) / (2 * PILOTS) for r in rows]
        p[i, j], p[j, i] = x + 1j * y, x - 1j * y
        banks[f"{i},{j}"] = rows
    times = (64, 4096)
    pilot = [quadratures(u**t, 1, rng, PILOTS) for t in times]
    phases = [np.angle(amp(r)) for r in pilot]
    errors = [np.arcsin(np.sqrt(2) * radius(PILOTS) / abs(amp(r))) for r in pilot]
    lo, hi = (phases[0] - errors[0]) / 64, (phases[0] + errors[0]) / 64
    k1 = np.ceil((4096 * lo - phases[1] - errors[1]) / (2 * np.pi))
    k2 = np.floor((4096 * hi - phases[1] + errors[1]) / (2 * np.pi))
    if k1 != k2 or min(lo + np.pi / 64, np.pi / 64 - hi) <= 0:
        raise ArithmeticError("Direct material pilot did not fix the winding")
    long = (phases[1] + 2 * np.pi * k1) / 4096
    return (
        p,
        long,
        errors[1] / 4096,
        {
            "selector_diagonal": counts.tolist(),
            "selector_pair_banks": banks,
            "direct_clock_quadratures": pilot,
            "direct_angle": long,
            "direct_angle_radius": errors[1] / 4096,
            "turns": int(k1),
        },
    )


def theory(p, angle, t, cadence, error):
    # Finite upper bounds for estimates formed from independent component and phase pilots.
    ep = np.sqrt(2) * radius(PILOTS) / 2
    if not cadence:
        u = np.exp(1j * t * angle)
        return BASIS + (u - 1) * p, abs(u - 1) * ep + (abs(p) + ep) * t * error
    u = np.exp(1j * cadence * angle)
    weights = np.diag(p).real
    z = 1 + (u - 1) * weights
    return np.diag(z ** (t // cadence)), np.diag(
        (t // cadence) * (abs(u - 1) * ep + (weights + ep) * cadence * error)
    )


def spectrometer(circuit, p, angle, error, cadence, rng):
    panels, trace = [], []
    largest_violation = -1.0
    for n in TURNS:
        t = n * SPACING
        matrix = circuit.transfer(t, cadence)
        expected, bound = theory(p, angle, t, cadence, error)
        rows = {}
        for i in range(3):
            for j in range(3):
                if i != j and n not in (1, 3):
                    continue
                row = quadratures(matrix[i, j], 1, rng)
                rows[f"{i},{j}"] = row
                excess = (
                    abs(amp(row) - expected[i, j])
                    - bound[i, j]
                    - np.sqrt(2) * radius(SHOTS)
                )
                largest_violation = max(largest_violation, excess)
        trace.append(sum(amp(rows[f"{j},{j}"]) for j in range(3)) / 3)
        panel = {"ticks": t, "transfer_rows": rows}
        if n in (1, 3):
            read = np.array(
                [[amp(rows[f"{i},{j}"]) for j in range(3)] for i in range(3)]
            )
            panel["singular_values_of_transfer_minus_identity"] = np.linalg.svd(
                read - BASIS, compute_uv=False
            ).tolist()
        panels.append(panel)
    hankel = np.array([[trace[i + j] for j in range(3)] for i in range(3)])
    sv = np.linalg.svd(hankel, compute_uv=False)
    cutoff = 3 * np.sqrt(2) * radius(SHOTS)
    return {
        "panels": panels,
        "trace_re_im": [[v.real, v.imag] for v in trace],
        "hankel_singular_values": sv.tolist(),
        "singular_error": cutoff,
        "resolved_trace_frequencies": int(np.sum(sv > cutoff)),
        "largest_excess_over_held_prediction_bound": largest_violation,
    }


def pulse(i, j, phase):
    b = BASIS.copy()
    b[i, i] = b[j, j] = 1 / np.sqrt(2)
    b[j, i] = np.exp(1j * phase) / np.sqrt(2)
    b[i, j] = -np.exp(-1j * phase) / np.sqrt(2)
    return b


def current(matrix, rng, dephase):
    rows = {}
    for i, j in PAIRS:
        source = matrix @ pulse(i, j, 0)[:, i]
        rho = np.outer(source, source.conjugate())
        if dephase:
            rho = np.diag(np.diag(rho))
        cuts = []
        for k in range(4):
            b = pulse(i, j, k * np.pi / 2)
            pop = np.diag(b.conj().T @ rho @ b).real
            cuts.append(draw(rng, SHOTS, [*pop, 1 - pop.sum()]))
        counts = np.array(cuts)
        a = (counts[0, i] - counts[2, i]) / SHOTS + 1j * (
            counts[1, i] - counts[3, i]
        ) / SHOTS
        rows[f"{i},{j}"] = {
            "tag_0_1_2_refused": counts.tolist(),
            "harmonic_re_im": [a.real, a.imag],
            "visibility": abs(a),
        }
    return rows
