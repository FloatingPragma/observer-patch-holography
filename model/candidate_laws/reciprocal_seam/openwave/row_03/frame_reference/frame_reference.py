"""Frame populations of one cell after the registered feedback processes (row 03, link 10).

From the RER root, with NumPy, SciPy, SymPy and mpmath (SciPy enters through the registered generator's module):

    python3 -B model/candidate_laws/reciprocal_seam/openwave/row_03/frame_reference/frame_reference.py
    python3 -B model/candidate_laws/reciprocal_seam/openwave/row_03/frame_reference/frame_reference.py --verify

Owner O runs a process word on the hand of its cell: an ordered sequence of sharp port-zero reads, instructions and
booked pulses of pi/6. Count observer W reads the populations of the four port-zero frames in the reference that the
word leaves, and the log ratios of those populations are divided by O's click lines. The criteria are in prereg.json,
written before any population was computed. Levels, weights and frames are exact (SymPy); propagators and stationary
populations use 80 significant digits (mpmath); a second method runs in float64 on every connected port. No count is
drawn and no seed enters. Without an argument the script writes frame-reference.json beside this file; with --verify
it recomputes, compares with that receipt and writes nothing.
"""
from hashlib import sha256
from itertools import combinations
import json
import os
from pathlib import Path
import sys

from mpmath import mp
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))
from model.executable_model.carrier import CELL_SEAMS  # noqa: E402
from model.experiments.joined_seam.replay import KAPPA  # noqa: E402
from model.candidate_laws.reciprocal_seam.clocks.audit import GAP, UNIT, pulse_probabilities  # noqa: E402
from model.candidate_laws.reciprocal_seam.openwave.row_02.energy_exchange.tag_phase import chamber  # noqa: E402

LAW = "model/candidate_laws/reciprocal_seam"
RECEIPT = HERE / "frame-reference.json"
INPUTS = [f"{LAW}/SPEC.md", f"{LAW}/CLOCKS.md", f"{LAW}/coupled/coupled_run.cpp", f"{LAW}/clocks/audit.py",
          f"{LAW}/clocks/results.json", f"{LAW}/openwave/row_02/energy_exchange/tag_phase.py",
          "model/executable_model/carrier.py", "model/experiments/joined_seam/replay.py"]
KERNEL_GUARD = "if((before==2&&other==0)||(other==2&&before==0)){"

mp.dps = 80
ZERO = mp.mpf(10) ** -40          # numerical zero of prereg.json
NULL = mp.mpf(10) ** -50          # a singular value below this is zero
TOLERANCE = mp.mpf(1) / 100       # held-out gaps: relative agreement with the fixed constant
PROGRAM_PULSES = (0, 1, 2, 3)     # tier 2: pulses after a click and after no click
HAND_PROGRAM_PULSES = (0, 1, 3, 12, 79, 182)
CHANGED = (1, 2)                  # control 4: ports 1 and 2 disconnected


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def number(value):
    """A float for the receipt; None stays None."""
    return None if value is None else float(value)


def holds_object(value):
    return isinstance(value, dict) or (isinstance(value, list) and any(holds_object(item) for item in value))


def compact(value, indent=0):
    """JSON text with one line for a list of plain values and for a short object."""
    flat = json.dumps(value)
    if not holds_object(value) or len(flat) + indent <= 118:
        return flat
    pad = " " * (indent + 1)
    if isinstance(value, dict):
        rows = [f"{pad}{json.dumps(key)}: {compact(item, indent + 1)}" for key, item in value.items()]
        return "{\n" + ",\n".join(rows) + "\n" + " " * indent + "}"
    return "[\n" + ",\n".join(pad + compact(item, indent + 1) for item in value) + "\n" + " " * indent + "]"


# ---------------------------------------------------------------- exact cell (SymPy)

def exact_cell(removed=()):
    """Exact port-zero levels, weights and frames of the registered one-load generator on the open seams."""
    seams = [seam for seam in CELL_SEAMS if not set(seam) & set(removed)]
    half = sp.Rational(1, 2)
    generator = sp.zeros(12)
    for a, b in seams:
        generator[a, a] += KAPPA + half
        generator[b, b] += KAPPA + half
        generator[a, b] -= half
        generator[b, a] -= half
    assert np.array_equal(np.array(generator.tolist(), dtype=float), chamber(seams))
    common = KAPPA * sum(0 in seam for seam in seams)          # contrast term of a load at port zero
    shifted = generator - generator[0, 0] * sp.eye(12)         # the same invariant subspace, better conditioned
    start = sp.zeros(12, 1)
    start[0] = 1
    krylov = [start]
    while sp.Matrix.hstack(*krylov, shifted * krylov[-1]).rank() > len(krylov):
        krylov.append(shifted * krylov[-1])
    basis = sp.Matrix.hstack(*krylov)
    relation = (basis.T * basis).LUsolve(basis.T * (shifted * krylov[-1]))
    assert basis * relation == shifted * krylov[-1], "the span of the port-zero load is not invariant"
    x = sp.symbols("x")
    minimal = sp.Poly(x ** len(krylov) - sum(relation[i] * x ** i for i in range(len(krylov))), x)
    roots = sorted(sp.roots(minimal, x), key=float)
    assert len(roots) == len(krylov)
    weights, frames = [], []
    for root in roots:
        vector = start
        for other in roots:
            if other != root:
                vector = ((shifted - other * sp.eye(12)) * vector / (root - other)).applyfunc(
                    lambda entry: sp.radsimp(sp.expand(entry)))
        assert all(sp.simplify(entry) == 0 for entry in shifted * vector - root * vector)
        weight = sp.nsimplify(sp.simplify(vector[0]))
        weights.append(weight)
        frames.append(vector / sp.sqrt(weight))
    assert sp.simplify(sum(weights) - 1) == 0
    levels = [sp.simplify(root + generator[0, 0] - common) for root in roots]
    return {"seams": seams, "generator": generator, "common": common, "krylov": basis, "levels": levels,
            "weights": weights, "frames": frames}


def high(expression):
    return mp.mpf(str(sp.N(expression, mp.dps + 20)))


# ---------------------------------------------------------------- first method: 80 digits on the invariant span

def kron(a, b):
    out = mp.zeros(a.rows * b.rows, a.cols * b.cols)
    for i in range(a.rows):
        for j in range(a.cols):
            if a[i, j] != 0:
                for k in range(b.rows):
                    for m in range(b.cols):
                        out[i * b.rows + k, j * b.cols + m] = a[i, j] * b[k, m]
    return out


def norm(matrix):
    return mp.mnorm(matrix, 1)


class Hand:
    """One load on the span of e_0, H e_0, H^2 e_0, ... of a cell, in an orthonormal basis that starts with e_0."""

    def __init__(self, cell):
        self.cell = cell
        size = cell["krylov"].cols
        columns = []
        for j in range(size):
            vector = mp.matrix([mp.mpf(entry.p) / entry.q for entry in cell["krylov"][:, j]])
            for _ in range(2):
                for earlier in columns:
                    vector = vector - (earlier.T * vector)[0] * earlier
            columns.append(vector / mp.sqrt((vector.T * vector)[0]))
        basis = mp.zeros(12, size)
        for j, column in enumerate(columns):
            basis[:, j] = column
        full = mp.matrix(12, 12)
        for i in range(12):
            for j in range(12):
                full[i, j] = mp.mpf(cell["generator"][i, j].p) / cell["generator"][i, j].q
        self.size, self.basis = size, basis
        self.generator = basis.T * full * basis
        self.invariance_residual = norm(full * basis - basis * self.generator)
        self.levels = [high(level) for level in cell["levels"]]
        self.frames = [basis.T * mp.matrix([high(entry) for entry in frame]) for frame in cell["frames"]]
        self.frame_norm_defect = max(abs((f.T * f)[0] - 1) for f in self.frames)
        self.identity = mp.eye(size)
        self.click = mp.zeros(size)
        self.click[0, 0] = 1                                   # e_0 is the first basis vector
        self.pulse = mp.expm(-1j * (mp.pi / 6) * self.generator)
        spectral = mp.zeros(size)
        for level, frame in zip(self.levels, self.frames):
            spectral += mp.exp(-1j * (mp.pi / 6) * (level + cell["common"])) * (frame * frame.T)
        self.pulse_defect = max(norm(self.pulse - spectral), norm(self.pulse * self.pulse.H - self.identity))
        self._powers = {0: self.identity, 1: self.pulse}

    def pulses(self, n):
        if n not in self._powers:
            self._powers[n] = self.pulse ** n
        return self._powers[n]

    # words, as lists of Kraus operators
    def exposure(self, n):
        """n booked pulses with no read."""
        return [self.pulses(n)]

    def service(self, n):
        """Booked exposure of n pulses, then the sharp port-zero read that no instruction uses."""
        return [self.click * self.pulses(n), (self.identity - self.click) * self.pulses(n)]

    def program(self, a, b):
        """One round: sharp port-zero read; a pulses after a click, b pulses after no click."""
        return [self.pulses(a) * self.click, self.pulses(b) * (self.identity - self.click)]

    def apply(self, kraus, state):
        out = mp.zeros(self.size)
        for operator in kraus:
            out += operator * state * operator.H
        return out

    def populations(self, state):
        values = [(frame.T * state * frame)[0] for frame in self.frames]
        assert max(abs(mp.im(v)) for v in values) < ZERO
        return [mp.re(v) for v in values]

    def pure(self, amplitudes):
        """A state given by amplitudes on the frames."""
        vector = mp.zeros(self.size, 1)
        for amplitude, frame in zip(amplitudes, self.frames):
            vector += amplitude * frame
        return vector * vector.H

    def stationary(self, kraus):
        """Cesaro projector of the repeated word: R (L* R)^-1 L* on the null spaces of S - 1."""
        size = self.size ** 2
        channel = mp.zeros(size)
        for operator in kraus:
            channel += kron(operator, operator.conjugate())
        left, values, right = mp.svd_c(channel - mp.eye(size))
        null = [i for i in range(size) if values[i] < NULL]
        assert null, "a channel has a stationary state"
        r = mp.zeros(size, len(null))
        l = mp.zeros(size, len(null))
        for column, i in enumerate(null):
            r[:, column] = right[i, :].H
            l[:, column] = left[:, i]
        projector = r * mp.inverse(l.H * r) * l.H
        floats = np.array(channel.tolist(), dtype=complex)
        moduli = np.linalg.eigvals(floats)
        rotating = int(np.sum((abs(moduli) > 1 - 1e-9) & (abs(moduli - 1) > 1e-9)))
        below = sorted(abs(moduli[abs(moduli - 1) > 1e-9]))
        return {"channel": channel, "projector": projector, "null_dimension": len(null),
                "largest_zero_singular_value": max(values[i] for i in null),
                "smallest_nonzero_singular_value": min(values[i] for i in range(size) if i not in null),
                "eigenvalues_of_modulus_one_other_than_one": rotating,
                "largest_modulus_of_another_eigenvalue": float(below[-1]) if below else 0.0,
                "unital": norm(self.apply(kraus, self.identity) - self.identity) < ZERO}

    def limit(self, found, state):
        size = self.size
        vector = mp.matrix([state[i, j] for i in range(size) for j in range(size)])
        image = found["projector"] * vector
        residual = norm(found["channel"] * image - image)
        out = mp.zeros(size)
        for i in range(size):
            for j in range(size):
                out[i, j] = image[i * size + j]
        assert residual < ZERO and abs(sum(out[i, i] for i in range(size)) - sum(state[i, i] for i in range(size))) < ZERO
        return out, residual


def classify(populations, levels):
    """The reader and the three classes of prereg.json. The constant is fixed on the first gap."""
    size = len(levels)
    pairs = list(combinations(range(size), 2))
    out = {"populations": [number(p) for p in populations]}
    occupied = [p > ZERO for p in populations]
    logs = {(k, m): mp.log(populations[k] / populations[m]) for k, m in pairs if occupied[k] and occupied[m]}
    betas = {pair: value / (levels[pair[1]] - levels[pair[0]]) for pair, value in logs.items()}
    out["largest_abs_log_ratio"] = number(max((abs(v) for v in logs.values()), default=None))
    out["beta_on_each_line"] = [{"frames": list(pair), "line": number(levels[pair[1]] - levels[pair[0]]),
                                 "beta": number(betas[pair])} if pair in betas else
                                {"frames": list(pair), "line": number(levels[pair[1]] - levels[pair[0]]), "beta": None}
                                for pair in pairs]
    if not all(occupied):
        out.update({"class": "X", "reason": "a frame is empty", "empty_frames": [k for k in range(size) if not occupied[k]]})
        return out
    if max(abs(v) for v in logs.values()) <= ZERO:
        out.update({"class": "N", "reason": "every log ratio is zero"})
        return out
    fixed = betas[(0, 1)]
    held = [betas[(k, k + 1)] for k in range(1, size - 1)]
    out["beta_fixed_on_the_first_gap"] = number(fixed)
    out["beta_on_the_held_out_gaps"] = [number(v) for v in held]
    if abs(logs[(0, 1)]) <= ZERO:
        out.update({"class": "X", "reason": "the fixed gap reads zero and another gap does not"})
        return out
    deviation = max(abs(v - fixed) / abs(fixed) for v in held)
    out["largest_relative_deviation_of_a_held_out_gap"] = number(deviation)
    if deviation <= TOLERANCE and fixed > 0:
        out.update({"class": "P", "reason": "one positive constant"})
    elif deviation <= TOLERANCE:
        out.update({"class": "X", "reason": "one negative constant"})
    else:
        out.update({"class": "X", "reason": "a held-out gap deviates by more than 1 percent"})
    return out


# ---------------------------------------------------------------- second method: float64 on all twelve ports

class FloatHand:
    """The same words in float64 on every connected port, with pulse words and frames from a numerical eigendecomposition.

    The common diagonal of the generator is removed first: it is a common phase of every pulse word and changes no
    channel, and without it the phases of a long word keep full float64 accuracy.
    """

    def __init__(self, removed=()):
        seams = [seam for seam in CELL_SEAMS if not set(seam) & set(removed)]
        ports = [port for port in range(12) if port not in removed]
        full = chamber(seams)
        self.size = len(ports)
        self.generator = full[np.ix_(ports, ports)] - full[0, 0] * np.eye(self.size)
        self.values, self.vectors = np.linalg.eigh(self.generator)
        index = np.cumsum(np.r_[0, np.diff(self.values) > 1e-7])
        self.frames = []
        for k in range(index.max() + 1):
            block = self.vectors[:, index == k]
            part = block @ block[0]
            if part @ part > 1e-12:
                self.frames.append(part / np.sqrt(part @ part))
        self.click = np.zeros((self.size, self.size))
        self.click[0, 0] = 1
        self.rest = np.eye(self.size) - self.click

    def pulses(self, n):
        return (self.vectors * np.exp(-1j * n * UNIT * self.values)) @ self.vectors.T

    def service(self, n):
        return [self.click @ self.pulses(n), self.rest @ self.pulses(n)]

    def program(self, a, b):
        return [self.pulses(a) @ self.click, self.pulses(b) @ self.rest]

    def pure(self, amplitudes):
        vector = sum(a * f for a, f in zip(amplitudes, self.frames))
        return np.outer(vector, vector.conj())

    def populations(self, state):
        return np.array([np.real(f @ state @ f) for f in self.frames])

    @staticmethod
    def apply(kraus, state):
        return sum(k @ state @ k.conj().T for k in kraus)

    def limit(self, kraus, states):
        """The states after at least N rounds, applied in blocks of 64; N comes from the channel's own eigenvalues.

        N makes every decaying part smaller than 1e-14. Longer squaring is avoided: it amplifies float64 rounding.
        """
        channel = sum(np.kron(k, k.conj()) for k in kraus)
        moduli = np.abs(np.linalg.eigvals(channel))
        decaying = moduli[(moduli < 1 - 1e-9) & (moduli > 1e-12)]
        rounds = int(np.ceil(np.log(1e-14) / np.log(decaying.max()))) if len(decaying) else 1
        block = np.linalg.matrix_power(channel, 64)
        vectors = np.stack([state.reshape(-1) for state in states], axis=1)
        for _ in range(-(-rounds // 64)):
            vectors = block @ vectors
        return [vectors[:, i].reshape(self.size, self.size) for i in range(len(states))]


# ---------------------------------------------------------------- tier 1 pieces that are integer checks

def primary_guard(before, other):
    """The strict branch of Run::process in coupled/coupled_run.cpp."""
    return (before == 2 and other == 0) or (other == 2 and before == 0)


def primary_repair_on_one_load():
    kernel = (ROOT / LAW / "coupled/coupled_run.cpp").read_text()
    assert KERNEL_GUARD in kernel, "the registered kernel has another guard"
    gateways = {str(peer): "strict" if primary_guard(1, peer) else "quiet" for peer in (0, 1, 2)}
    internal = [abs(int(port == a) - int(port == b)) for port in range(12) for a, b in CELL_SEAMS]
    fires = sorted((a, b) for a in range(3) for b in range(3) if primary_guard(a, b))
    return {"guard_in_the_registered_kernel": KERNEL_GUARD,
            "one_load_owner_against_peer_load": gateways,
            "internal_seam_evaluations_on_the_12_one_load_words": len(internal),
            "internal_evaluations_with_contrast_one": int(sum(c == 1 for c in internal)),
            "internal_evaluations_with_contrast_two": int(sum(c == 2 for c in internal)),
            "load_pairs_on_which_the_guard_fires": [list(pair) for pair in fires],
            "strict_writes_on_the_hand": int(sum(c == 2 for c in internal) + sum(v == "strict" for v in gateways.values()))}


def registered_exposures():
    record = json.loads((ROOT / LAW / "clocks/results.json").read_text())
    arm = record["native_terminal_spectroscopy"]["arms"][0]
    assert arm["arm"] == "outbound"
    comparison = record["separately_instrumented_readout_comparison"]
    assert sum(comparison["productive_new_remote_origins"]) == 79 and comparison["seal_version"] == 12
    assert comparison["terminal_roundtrip_exposure_pi_over_six"] == 182
    return record["release"], [int(row[0]) for row in arm["bins"]]


# ---------------------------------------------------------------- the run

def summary(rows):
    counts = {"N": 0, "P": 0, "X": 0}
    for row in rows:
        counts[row["class"]] += 1
    return counts


def deviation_range(rows):
    """Smallest and largest relative deviation of a held-out gap among classified rows."""
    values = [row["largest_relative_deviation_of_a_held_out_gap"] for row in rows
              if "largest_relative_deviation_of_a_held_out_gap" in row]
    return [min(values), max(values)] if values else None


def short(entry):
    """A classification without the per-line table (kept for the rows of the long lists)."""
    return {key: value for key, value in entry.items() if key != "beta_on_each_line"}


def run(progress=False):
    def say(text):
        if progress:
            print(text, file=sys.stderr, flush=True)

    release, exposures = registered_exposures()
    out = {"prereg": "prereg.json", "prereg_sha256": digest(HERE / "prereg.json"),
           "inputs_sha256": {name: digest(ROOT / name) for name in INPUTS},
           "release_of_the_booked_exposures": release,
           "current_reciprocal_seam_release": "20261203-electric-seams-v1 (no run file is read: one cell, exact)",
           "seed": "none: every reading is an exact probability",
           "precision": {"significant_digits": mp.dps, "numerical_zero": float(ZERO), "zero_singular_value": float(NULL),
                         "held_out_tolerance_relative": float(TOLERANCE)},
           "units": "booked exposure of O in pulses of pi/6; levels in native units above the common contrast energy"}

    exact = {"complete_cell": exact_cell(), "ports_1_and_2_disconnected": exact_cell(CHANGED)}
    hands = {name: Hand(cell) for name, cell in exact.items()}
    floats = {"complete_cell": FloatHand(), "ports_1_and_2_disconnected": FloatHand(CHANGED)}
    out["cells"] = {name: {"common_contrast_energy_per_load": int(cell["common"]),
                           "levels_above_the_common_energy": [str(v) for v in cell["levels"]],
                           "port_zero_frame_weights": [str(v) for v in cell["weights"]],
                           "independent_gaps": [str(sp.simplify(b - a)) for a, b in zip(cell["levels"], cell["levels"][1:])],
                           "lines": [{"frames": [k, m], "line": str(sp.simplify(cell["levels"][m] - cell["levels"][k])),
                                      "value": float(cell["levels"][m] - cell["levels"][k])}
                                     for k, m in combinations(range(len(cell["levels"])), 2)]}
                    for name, cell in exact.items()}
    hand, floating = hands["complete_cell"], floats["complete_cell"]
    assert [str(v) for v in exact["complete_cell"]["weights"]] == ["1/12", "1/4", "5/12", "1/4"]
    assert abs(float(exact["complete_cell"]["levels"][1]) - GAP) < 1e-15

    # preparations, by amplitudes on the frames (uniform mode = frame 0, bright slow mode = frame 1)
    weights = [high(w) for w in exact["complete_cell"]["weights"]]
    root_half = 1 / mp.sqrt(2)
    amplitudes = {"A": [mp.sqrt(w) for w in weights], "B": [root_half, root_half, 0, 0], "C": [root_half, 1j * root_half, 0, 0]}
    states = {name: hand.pure(a) for name, a in amplitudes.items()}
    states["D"] = hand.identity / 12
    float_states = {name: floating.pure([complex(a) for a in amplitudes[name]]) for name in "ABC"}
    float_states["D"] = np.eye(12) / 12
    assert norm(states["A"] - hand.click) < ZERO                 # the port-zero load is e_0
    uniform = np.full(12, 1 / np.sqrt(12))
    assert min(abs(uniform @ floating.frames[0]), 1) > 1 - 1e-12  # frame 0 is the uniform mode

    # the registered click law on the fresh preparations (SPEC item 5), at the 33 registered exposures
    law_gap = 0.0
    for n in exposures:
        expected = pulse_probabilities(np.array([n]), GAP)[0]
        for axis, name in enumerate("BC"):
            state = hand.apply(hand.exposure(n), states[name])
            law_gap = max(law_gap, abs(float(mp.re(state[0, 0])) - expected[axis]))
    out["checks"] = {
        "invariance_of_the_span_exact": True,
        "invariance_residual_at_80_digits": {name: number(h.invariance_residual) for name, h in hands.items()},
        "frame_norm_defect": {name: number(h.frame_norm_defect) for name, h in hands.items()},
        "pulse_against_its_spectral_form_and_unitarity": {name: number(h.pulse_defect) for name, h in hands.items()},
        "largest_difference_from_the_registered_click_law_at_the_33_exposures": law_gap}
    assert all(h.invariance_residual < ZERO and h.frame_norm_defect < ZERO and h.pulse_defect < ZERO for h in hands.values())
    assert law_gap < 1e-12

    worst = {"difference": 0.0, "where": ""}

    def judge(populations, second, where, levels=hand.levels):
        """Classify, and compare the judged populations with the second method."""
        difference = float(np.abs(np.array([float(p) for p in populations]) - second).max())
        if difference > worst["difference"]:
            worst.update({"difference": difference, "where": where})
        return classify(populations, levels)

    # ---- tier 1a: primary repair on the one-load owner
    repair = primary_repair_on_one_load()
    assert repair["strict_writes_on_the_hand"] == 0
    direct = {name: judge(hand.populations(states[name]), floating.populations(float_states[name]), f"preparation {name}")
              for name in "ABCD"}
    tier1 = {"T1a_primary_repair": {**repair, "effect_on_the_hand": "identity: the quiet branch in every state",
                                    "post_process": direct}}

    # ---- tier 1b: journal renewal with the supplied hand programs (unread pulses)
    change, rows = mp.mpf(0), []
    for n in HAND_PROGRAM_PULSES:
        for name in "ABCD":
            after = hand.populations(hand.apply(hand.exposure(n), states[name]))
            second = floating.populations(floating.pulses(n) @ float_states[name] @ floating.pulses(n).conj().T)
            change = max(change, max(abs(p - q) for p, q in zip(after, hand.populations(states[name]))))
            rows.append({"pulses": n, "preparation": name, **short(judge(after, second, f"{n} unread pulses from {name}"))})
    tier1["T1b_journal_with_hand_program"] = {"pulses": list(HAND_PROGRAM_PULSES),
                                              "largest_change_of_a_frame_population": number(change),
                                              "classes": summary(rows), "rows": rows}
    say("tier 1b done")

    # ---- tier 1c: booked clock service, read unused
    one_pass, repeated = [], []
    for n in exposures:
        word, float_word = hand.service(n), floating.service(n)
        for name in "ABCD":
            after = hand.populations(hand.apply(word, states[name]))
            second = floating.populations(floating.apply(float_word, float_states[name]))
            one_pass.append({"pulses": n, "preparation": name, **short(judge(after, second, f"one pass at {n} pulses from {name}"))})
        found = hand.stationary(word)
        row = {"pulses": n, "unital": bool(found["unital"]), "null_dimension": found["null_dimension"],
               "smallest_nonzero_singular_value": number(found["smallest_nonzero_singular_value"]),
               "eigenvalues_of_modulus_one_other_than_one": found["eigenvalues_of_modulus_one_other_than_one"],
               "largest_modulus_of_another_eigenvalue": found["largest_modulus_of_another_eigenvalue"], "from": {}}
        seconds = floating.limit(float_word, [float_states[name] for name in "ABC"])
        for name, second in zip("ABC", seconds):
            state, _ = hand.limit(found, states[name])
            row["from"][name] = short(judge(hand.populations(state), floating.populations(second),
                                            f"repeated service at {n} pulses from {name}"))
        repeated.append(row)
        say(f"tier 1c exposure {n}")
    tier1["T1c_booked_clock_service"] = {
        "exposures_in_pulses": exposures,
        "one_pass": {"classes": summary(one_pass),
                     "classes_by_preparation": {name: summary([r for r in one_pass if r["preparation"] == name]) for name in "ABCD"},
                     "relative_deviation_of_a_held_out_gap_smallest_and_largest": {
                         name: deviation_range([r for r in one_pass if r["preparation"] == name]) for name in "ABC"},
                     "rows": one_pass},
        "repeated_word": {"classes": summary([r["from"][name] for r in repeated for name in "ABC"]),
                          "every_word_unital": all(r["unital"] for r in repeated),
                          "every_stationary_state_unique": all(r["null_dimension"] == 1 for r in repeated),
                          "exposures_with_a_unique_stationary_state": sum(r["null_dimension"] == 1 for r in repeated),
                          "exposures_with_two_stationary_dimensions": [r["pulses"] for r in repeated if r["null_dimension"] == 2],
                          "largest_abs_log_ratio_where_unique": max(
                              r["from"][name]["largest_abs_log_ratio"] or 0.0
                              for r in repeated if r["null_dimension"] == 1 for name in "ABC"),
                          "relative_deviation_of_a_held_out_gap_where_two_dimensions": {
                              name: deviation_range([r["from"][name] for r in repeated if r["null_dimension"] == 2])
                              for name in "ABC"},
                          "slowest_word": {key: min(repeated, key=lambda r: r["smallest_nonzero_singular_value"])[key]
                                           for key in ("pulses", "smallest_nonzero_singular_value",
                                                       "largest_modulus_of_another_eigenvalue")},
                          "largest_abs_log_ratio": max(r["from"][name]["largest_abs_log_ratio"] or 0.0
                                                       for r in repeated for name in "ABC"),
                          "rows": repeated}}
    out["tier_1"] = tier1

    # ---- tier 2: read-conditioned hand programs
    def programs(which, float_which, preparations, float_preparations):
        rows = []
        for a in PROGRAM_PULSES:
            for b in PROGRAM_PULSES:
                found = which.stationary(which.program(a, b))
                row = {"pulses_after_click": a, "pulses_after_no_click": b, "unital": bool(found["unital"]),
                       "null_dimension": found["null_dimension"],
                       "smallest_nonzero_singular_value": number(found["smallest_nonzero_singular_value"]),
                       "eigenvalues_of_modulus_one_other_than_one": found["eigenvalues_of_modulus_one_other_than_one"],
                       "largest_modulus_of_another_eigenvalue": found["largest_modulus_of_another_eigenvalue"], "from": {}}
                seconds = float_which.limit(float_which.program(a, b), [float_preparations[name] for name in preparations])
                for (name, state), second in zip(preparations.items(), seconds):
                    final, _ = which.limit(found, state)
                    row["from"][name] = judge(which.populations(final), float_which.populations(second),
                                              f"program ({a}, {b}) on {which.size} frames from {name}", which.levels)
                classes = {entry["class"] for entry in row["from"].values()}
                spread = max(abs(x - y) for one in row["from"].values() for other in row["from"].values()
                             for x, y in zip(one["populations"], other["populations"]))
                row["same_population_from_every_preparation"] = bool(spread < 1e-30)
                row["class"] = classes.pop() if len(classes) == 1 else "mixed"
                rows.append(row)
                say(f"program ({a}, {b}) on {which.size} frames: {row['class']}")
        return rows

    rows = programs(hand, floating, {name: states[name] for name in "ABC"}, float_states)
    feedback = [r for r in rows if not r["unital"]]
    out["tier_2"] = {
        "classes_of_all_48_stationary_populations": summary([e for r in rows for e in r["from"].values()]),
        "programs_unital": [[r["pulses_after_click"], r["pulses_after_no_click"]] for r in rows if r["unital"]],
        "classes_of_the_unital_programs": summary([e for r in rows if r["unital"] for e in r["from"].values()]),
        "classes_of_the_feedback_programs": summary([e for r in feedback for e in r["from"].values()]),
        "feedback_programs_with_four_occupied_frames": sum(
            all(min(e["populations"]) > float(ZERO) for e in r["from"].values()) for r in feedback),
        "smallest_relative_deviation_of_a_held_out_gap_on_a_feedback_program": min(
            (e["largest_relative_deviation_of_a_held_out_gap"] for r in feedback for e in r["from"].values()
             if "largest_relative_deviation_of_a_held_out_gap" in e), default=None),
        "closest_feedback_reading": min(
            ({"program": [r["pulses_after_click"], r["pulses_after_no_click"]], "preparation": name,
              "relative_deviation_of_a_held_out_gap": e["largest_relative_deviation_of_a_held_out_gap"]}
             for r in feedback for name, e in r["from"].items()), key=lambda item: item["relative_deviation_of_a_held_out_gap"]),
        "rows": rows}

    # ---- controls
    controls = {}
    after_tier_1 = [r for r in tier1["T1b_journal_with_hand_program"]["rows"] + one_pass if r["preparation"] == "D"]
    controls["1_native_unital_preparation"] = {
        "read_directly": direct["D"], "after_tier_1_words": summary(after_tier_1),
        "largest_abs_log_ratio_after_tier_1_words": max(r["largest_abs_log_ratio"] for r in after_tier_1),
        "passes": direct["D"]["class"] == "N" and all(r["class"] == "N" for r in after_tier_1)}

    def planted(which, exponent):
        state = mp.zeros(which.size)
        for level, frame in zip(which.levels, which.frames):
            state += mp.exp(-exponent(level)) * (frame * frame.T)
        return classify(which.populations(state), which.levels)

    gibbs_state = mp.expm(-(hand.generator - exact["complete_cell"]["common"] * hand.identity) / 2)
    gibbs = classify(hand.populations(gibbs_state), hand.levels)
    controls["2_planted_gibbs_beta_one_half"] = {
        **gibbs, "largest_distance_of_a_beta_from_one_half": max(abs(r["beta"] - 0.5) for r in gibbs["beta_on_each_line"]),
        "exact_distance_at_80_digits": number(max(abs(mp.log(p / q) / (m - k) - mp.mpf(1) / 2) for (p, k), (q, m) in combinations(
            zip(hand.populations(gibbs_state), hand.levels), 2))),
        "passes": gibbs["class"] == "P"}
    controls["2_planted_gibbs_beta_one_half"]["passes"] &= controls["2_planted_gibbs_beta_one_half"]["exact_distance_at_80_digits"] < float(ZERO)
    curved = planted(hand, lambda level: level / 2 * (1 + level / 50))
    weights_reading = classify(weights, hand.levels)
    recorded = {(0, 1): -0.795, (0, 2): -0.536, (0, 3): -0.304, (1, 2): -0.316, (1, 3): 0.0, (2, 3): 0.827}
    controls["3_planted_non_gibbs"] = {
        "curved_exponent_E_over_2_times_1_plus_0p02_E": curved, "frame_weights": weights_reading,
        "frame_weights_against_cell_resonance": max(abs(r["beta"] - recorded[tuple(r["frames"])]) for r in weights_reading["beta_on_each_line"]),
        "passes": curved["class"] == "X" and weights_reading["class"] == "X"}
    controls["3_planted_non_gibbs"]["passes"] &= controls["3_planted_non_gibbs"]["frame_weights_against_cell_resonance"] < 5e-4

    changed, changed_float = hands["ports_1_and_2_disconnected"], floats["ports_1_and_2_disconnected"]
    changed_weights = [high(w) for w in exact["ports_1_and_2_disconnected"]["weights"]]
    changed_rows = programs(changed, changed_float, {"A": changed.pure([mp.sqrt(w) for w in changed_weights])},
                            {"A": changed_float.pure([float(mp.sqrt(w)) for w in changed_weights])})
    changed_gibbs = planted(changed, lambda level: level / 2)
    positives = [r for r in rows if r["class"] == "P"]
    controls["4_changed_cell"] = {
        "main_reading_positive": bool(positives),
        "condition": "applies to a class P main reading" if positives else "no main reading is class P, so the condition is not met; the reader is checked on the changed cell",
        "planted_gibbs_of_the_changed_generator": changed_gibbs,
        "classes_of_the_programs": summary(changed_rows),
        "classes_of_the_feedback_programs": summary([r for r in changed_rows if not r["unital"]]),
        "stationary_population_of_program_0_1": changed_rows[1]["from"]["A"]["populations"],
        "frame_weights_of_the_changed_cell": [float(w) for w in changed_weights],
        "rows": [{**{k: v for k, v in r.items() if k != "from"}, **short(r["from"]["A"])} for r in changed_rows]}
    moved = True
    for r in positives:
        twin = next(c for c in changed_rows if (c["pulses_after_click"], c["pulses_after_no_click"])
                    == (r["pulses_after_click"], r["pulses_after_no_click"]))
        main_beta = r["from"]["A"]["beta_fixed_on_the_first_gap"]
        moved &= twin["class"] == "P" and abs(twin["from"]["A"]["beta_fixed_on_the_first_gap"] - main_beta) <= 0.01 * abs(main_beta)
    controls["4_changed_cell"]["passes"] = bool(changed_gibbs["class"] == "P" and moved
                                                and abs(changed_gibbs["beta_fixed_on_the_first_gap"] - 0.5) < 1e-30)
    out["controls"] = controls

    out["second_method"] = {"what": "float64 on every connected port: pulse words and frames from eigh of the generator with its "
                                    "common diagonal removed, repeated rounds applied in blocks of 64",
                            "largest_difference_of_a_judged_population": worst["difference"],
                            "where_the_largest_difference_occurs": worst["where"], "criterion": 1e-9,
                            "passes": worst["difference"] < 1e-9}
    out["revisions_after_the_first_run"] = [
        "Second method only. Its first form took the n-th matrix power of a SciPy expm pulse and squared the channel "
        "until one further round changed the state by less than 1e-12. On the slowest word (repeated service at 97 "
        "pulses, second eigenvalue modulus 0.99967, smallest nonzero singular value 3.3e-4) it differed from the first "
        "method by 1.53e-9, above the criterion of 1e-9; with the rounds applied one by one it differed by 5.9e-9. The "
        "cause is float64 rounding of the 97th matrix power of the pulse (unitarity defect 3.2e-13), amplified by the "
        "slow decay of that word. The second method takes each pulse word from an eigendecomposition of the generator "
        "with its common diagonal removed and applies the rounds in blocks of 64. The criterion, the first method and "
        "every class are unchanged."]

    # ---- verdict by the rules of prereg.json
    tier1_entries = (list(direct.values()) + tier1["T1b_journal_with_hand_program"]["rows"] + one_pass
                     + [r["from"][name] for r in repeated for name in "ABC"])
    stationary_tier1 = [r["from"][name] for r in repeated for name in "ABC"]
    against = [r for r in feedback if all(e["class"] == "X" and min(e["populations"]) > float(ZERO) for e in r["from"].values())]
    out["verdict"] = {
        "tier_1_classes": summary(tier1_entries),
        "tier_1_stationary_classes": summary(stationary_tier1),
        "tier_1_class_P": sum(e["class"] == "P" for e in tier1_entries),
        "tier_2_class_P": sum(e["class"] == "P" for r in rows for e in r["from"].values()),
        "positive_for_link_10": any(e["class"] == "P" for e in tier1_entries) and controls["4_changed_cell"]["passes"],
        "positive_on_tier_2_only": bool(positives) and not any(e["class"] == "P" for e in tier1_entries),
        "feedback_programs_that_count_against_the_energy_reading": [
            [r["pulses_after_click"], r["pulses_after_no_click"]] for r in against],
        "all_controls_pass": all(c["passes"] for c in controls.values()) and out["second_method"]["passes"]}
    return out


#: The place where the float64 second method differs most from the exact one. It follows the last bits of the platform's
#: eigendecomposition, so the receipt comparison reads the size of that difference and leaves the place aside.
ROUNDING_LABELS = frozenset({"/second_method/where_the_largest_difference_occurs"})


def same(a, b, path=""):
    """Receipt comparison: numbers within 1e-9 (relative above 1), values below 1e-30 as zero.

    Returns the paths that differ. The entries of ROUNDING_LABELS are not compared."""
    if path in ROUNDING_LABELS:
        return []
    if isinstance(a, bool) or isinstance(b, bool) or a is None or b is None or isinstance(a, str):
        return [] if a == b else [path]
    if isinstance(a, (int, float)):
        if not isinstance(b, (int, float)):
            return [path]
        if abs(a) < 1e-30 and abs(b) < 1e-30:
            return []
        return [] if abs(a - b) <= 1e-9 * max(1.0, abs(a), abs(b)) else [path]
    if isinstance(a, dict):
        if not isinstance(b, dict) or a.keys() != b.keys():
            return [path + " (keys)"]
        return [miss for key in a for miss in same(a[key], b[key], f"{path}/{key}")]
    if isinstance(a, list):
        if not isinstance(b, list) or len(a) != len(b):
            return [path + " (length)"]
        return [miss for i, (x, y) in enumerate(zip(a, b)) for miss in same(x, y, f"{path}/{i}")]
    return [] if a == b else [path]


if __name__ == "__main__":
    verify = "--verify" in sys.argv[1:]
    result = json.loads(json.dumps(run(progress=not verify)))
    if verify:
        differences = same(result, json.loads(RECEIPT.read_text()))
        if differences:
            raise SystemExit("frame-reference.json differs from the recomputation at: " + ", ".join(differences[:8]))
        print("Verified frame-reference.json against the recomputation; nothing was written.")
    else:
        RECEIPT.write_text(compact(result) + "\n")
    verdict = result["verdict"]
    print("tier 1 classes:", verdict["tier_1_classes"], "stationary:", verdict["tier_1_stationary_classes"])
    print("tier 2 classes, feedback programs:", result["tier_2"]["classes_of_the_feedback_programs"],
          "unital programs:", result["tier_2"]["classes_of_the_unital_programs"])
    print("positive for link 10:", verdict["positive_for_link_10"], "| tier 2 only:", verdict["positive_on_tier_2_only"])
    print("controls:", {name: control["passes"] for name, control in result["controls"].items()},
          "second method:", result["second_method"]["passes"])
