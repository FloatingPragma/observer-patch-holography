"""Eight-seat phase return at the source pair with primary and pilot labels retained."""

import argparse
import json
from functools import cache
from hashlib import sha256
from math import asin, atan2, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import path

HERE = Path(__file__).parent
SEED = 20261217131831
N = 1 << 28
PIN = "57b5ebc92ba539315e063a56cd82cb53417efbe02d5e32f0f07cd96dc185420f"
LINKS = (0, 2, 4, 6)
I = np.eye(8, dtype=complex)
K = pi / 4
E = 2 / 108
P = path.BASIS @ path.BASIS.T
DELTA = 1e-6
FAMILY = 10000
EPS = sqrt(log(2 * FAMILY / DELTA) / (2 * N))


def check(a, b):
    if np.max(abs(np.asarray(a) - np.asarray(b))) > 2e-11:
        raise AssertionError((a, b))


def codes():
    raw = (HERE / "receipt.json").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    source = json.loads(raw)
    assert source["registration"]["manifest"] == path.sky.registration()["manifest"]
    return source["first_three_word_codes"]


@cache
def sector():
    fields = path.hardware()[1]
    assert fields == [0, 0, 0, 0, 1, 0, -1]
    reg = path.p.law.Sector(
        path.EDGES, {h: 4 * int(h == path.D) for h in path.HOMES}, fields
    )
    assert all(list(row) == fields for row in reg.fluxes)
    check(reg.electric, E)
    positions = [
        next(i for i, row in enumerate(reg.words) if row[reg.owners.index(h)] == 4)
        for h in path.HOMES
    ]
    return reg, np.ix_(positions, positions)


@cache
def gen(edges):
    sites = [site for k in edges for site in path.EDGES[k]]
    assert len(sites) == len(set(sites))
    sec, ordered = sector()
    return sec._generator(edges)[ordered]


@cache
def pulse(edges):
    return expm(-1j * gen(edges))


def mask(code):
    return tuple(edge for i, edge in enumerate(LINKS) if code & (1 << i))


def word(codes):
    out = ()
    for c in codes:
        if c % 8 < 6:
            out += path.move(*path.PAIRS[c % 8])
        for i in range(4):
            out += path.phase(i) * ((c >> (3 + 2 * i)) & 3)
    return out


def raw(seq):
    v = I
    for k in seq:
        v = pulse((k,)) @ v
    return v


def setup():
    info = path.checks()
    for k, g in enumerate(path.hardware()[0]):
        check(pulse((k,)), np.exp(-1j * E) * g)
    for code in range(1, 16):
        sel = mask(code)
        columns = path.BASIS[:, [LINKS.index(k) for k in sel]]
        check(gen(sel), E * I + 2 * K * columns @ columns.T)
        check(pulse(sel), np.exp(-1j * E) * (I + (-1 - 1j) * columns @ columns.T))
    for seq in [path.move(*pair) for pair in path.PAIRS] + [
        path.phase(i) for i in range(4)
    ]:
        gate = raw(seq)
        check(gate @ P, P @ gate)
    # The two inter-pair turns are indivisible for this conservation law.
    interrupted = raw(path.visit(0, 2)) @ I[:, 0]
    odd = np.vdot(interrupted, P @ interrupted).real
    # A coherence between D and B is sensitive to the unfinished move.
    broken = raw(path.visit(0, 2)) @ path.BASIS[:, 0]
    defect = 1 - np.vdot(broken, P @ broken).real
    check(odd, 0.5)
    check(defect, 0.25)
    return {**info, "common_field_per_layer": E, "first_half_loss_on_pure_odd": defect}


def idle(index):
    # Before the start only. Restore A on any sharp failure, then
    # repeat on the same branch. This is X+ rather than the X- source.
    v = raw(path.reset(index) + (2, 2))[:, index]
    check(abs(v), I[:, 2].real)
    failures = []
    for seq in [(2, 3), (2, 2, 3, 3, 3, 2, 2)]:
        v = raw(seq) @ v
        failures.append(np.linalg.norm(v[4:]) ** 2)
        v[4:] = 0
    check(np.linalg.norm(v) ** 2, 0.5)
    v = v * sqrt(2)
    check(abs(np.vdot((I[:, 2] + I[:, 3]) / sqrt(2), v)), 1)
    return v, failures


def reverse(seq):
    # Inverse exchanges, with the full positive electric cost paid again.
    return tuple(k for k in reversed(seq) for _ in range(3))


def prepare_echo(seq):
    w, adj = raw(seq), raw(reverse(seq))
    check(w @ P, P @ w)
    check(adj, np.exp(-4j * E * len(seq)) * w.conj().T)
    return w, adj


def returned(compiled, launch, code, m=1):
    w, adj = compiled
    return adj @ np.linalg.matrix_power(pulse(mask(code)), m) @ w @ launch


def detector(pair, axis, v):
    # Y is a local three-visit analyzer on just this pair. Read every
    # terminal position. In particular all nonreturns remain visible.
    seq, plus, minus = path.sky.analysis(2 * pair, axis)
    p = abs(raw(seq) @ v) ** 2
    other = [k for k in range(8) if k not in plus + minus]
    out = np.array([p[plus].sum(), p[minus].sum(), p[other].sum()])
    check(out.sum(), 1)
    return out


def signs(p, flip=1):
    return flip * (p[:, 0] - p[:, 1])


def readback(compiled, code, signal, launch, m=1):
    v = returned(compiled, launch, code, m)
    p = np.array([detector(signal // 2, a, v) for a in "ZY"])
    z, y = signs(p, (-1) ** signal)
    if signal < 2:
        w = compiled[0]
        power = abs(path.BASIS.T @ w @ launch) ** 2
        weights = 2 * power
        check(weights.sum(), 1)
        char = sum(weights[i] * (1j**m if code & (1 << i) else 1) for i in range(4))
        check(z + 1j * y, char)
        check(p[:, 2], (1 - abs(char) ** 2) / 2)
    else:
        check(p, [[0.5, 0.5, 0], [0.5, 0.5, 0]])
    return p


def measure(rng, p):
    # Keep all nonreturns. Sample the complete pair report per analyzer.
    p = np.where(p < 1e-16, 0, p)
    p = p / p.sum(axis=1)[:, None]
    counts = np.array([rng.multinomial(N, row) for row in p])
    assert abs(counts / N - p).max() < EPS
    assert abs(signs(counts / N) - signs(p)).max() < 2 * EPS
    return counts


def infer(z, y):
    # One masked exposure. No advance knowledge of its phase or weight.
    if z >= 1:
        raise ValueError("No resolved contrast")
    return ((1 - z) ** 2 + y * y) / (2 * (1 - z)), 2 * atan2(1 - z, y)


def principal(z, y):
    return atan2(y, z)


def bank(compiled, index, v, rng):
    # X is read on a third copy after checking exact return to the pair.
    samples = []
    for m in range(9):
        p = readback(compiled, 15, index, v, m)
        back = returned(compiled, v, 15, m)
        check(p[:, 2], 0)
        pos = detector(index // 2, "X", back)
        check(pos, [0.5, 0.5, 0] if index < 2 else [1, 0, 0])
        counts = measure(rng, np.vstack([p, pos]))
        z, y = signs(counts[:2] / N, (-1) ** index)
        x = signs(counts[2:] / N)[0]
        if index < 2:
            check(signs(p, (-1) ** index), [(1j**m).real, (1j**m).imag])
            error = abs(np.angle((z + 1j * y) * (-1j) ** m))
            assert error < asin(2 * sqrt(2) * EPS)
        else:
            error = None
        samples.append(
            {"m": m, "counts": counts.tolist(), "ZYX": [z, y, x], "phase_error": error}
        )
    return samples


def masked(compiled, target, rng):
    # Keep all returns in both detector arms. The third category
    # is the measured failure to land on either source seat.
    launch = I[:, 0]
    p = readback(compiled, target, 0, launch)
    check(readback(compiled, target, 1, I[:, 1]), p[:, [1, 0, 2]])
    z, y = signs(p)
    q, theta = infer(z, y)
    check(q * (theta - pi / 2), 0)
    w = compiled[0] @ launch
    reported = np.vdot(w, (gen(mask(target)) - E * I) @ w).real / K
    check(reported, q)
    counts = measure(rng, p)
    zz, yy = signs(counts / N)
    value, phi = infer(zz, yy)
    rho = sqrt((1 - zz) ** 2 + yy**2)
    # Intersect the detector error disc with possible chord directions.
    eta = 2 * sqrt(2) * EPS
    assert rho > eta
    bound = 2 * asin(eta / rho)
    assert abs(phi - theta) < bound
    return {
        "mask": target,
        "rates": p.tolist(),
        "counts": counts.tolist(),
        "work_in_k": reported,
        "from_chord": value,
        "phase": phi,
        "phase_error_bound": bound,
        "from_Y": yy,
        "from_Z": 1 - zz,
        "leakage": p[0, 2],
    }


def angular_survey(seq, rng):
    # Rotate the two rows before masking the lower-index half. Reverse
    # the rotation as part of the echo. No sector herald or reset.
    trials = []
    expected = []
    for i, axis in enumerate("XYZ"):
        a = prepare_echo(seq + path.analyze(axis))
        r = masked(a, 3, rng)
        trials.append(r)
        other = readback(a, 12, 0, I[:, 0])
        check(signs(other), [r["work_in_k"], 1 - r["work_in_k"]])
        # Direct high-bit observable on the odd component of the same
        # propagated sharp launch. Used only to check the inference.
        odd = path.BASIS.T @ raw(seq)[:, 0]
        op = np.kron(path.sky.PAULI[i], np.eye(2))
        expected.append(2 * np.vdot(odd, op @ odd).real)
        check(expected[-1], 2 * r["work_in_k"] - 1)
    # For the certified quarter turn, p = Y = 1-Z, so p-(1-p) = Y-Z.
    xyz = [t["from_Y"] + t["from_Z"] - 1 for t in trials]
    assert np.max(abs(np.array(xyz) - expected)) < 4 * EPS
    return {"masks": trials, "u": xyz, "r": np.linalg.norm(xyz), "expected": expected}


def coherence(compiled, rng):
    w, adj = compiled
    v = w @ I[:, 0]
    # Independent fair double pulse, hidden from the terminal reader.
    # Keep its two branches separate throughout each amplitude calculation.
    extra = pulse(LINKS) @ pulse(LINKS) @ v
    check(path.BASIS.T @ extra, -np.exp(-2j * E) * path.BASIS.T @ v)
    check(np.vdot(extra, P @ extra), 0.5)
    for axis in "XYZ":
        gates = raw(path.analyze(axis))
        check(
            abs(path.BASIS.T @ gates @ extra) ** 2, abs(path.BASIS.T @ gates @ v) ** 2
        )
    effect = adj @ pulse(LINKS)

    def read(z):
        return np.array([detector(0, a, effect @ z) for a in "ZY"])

    p = (read(v) + read(extra)) / 2
    check(p, [[0.5, 0.5, 0], [0.5, 0.5, 0]])
    # A sharp reading at a complete word boundary, carried on private records.
    # Average only the probabilities, never the amplitudes.
    known = sum(abs(v[j]) ** 2 * read(I[:, j]) for j in range(8))
    check(sum(abs(v[j]) ** 2 * P[j, j] for j in range(8)), 0.5)
    assert np.linalg.norm(signs(known)) < 0.95
    return {
        "missing_control": measure(rng, p).tolist(),
        "sharp_all_seats": measure(rng, known).tolist(),
        "sharp_rates": known.tolist(),
    }


def entry(code, rng):
    seq = word(code)
    compiled = prepare_echo(seq)
    v = idle(2)[0]
    for index, cost in ((0, 1), (1, 1), (2, 0)):
        y = compiled[0] @ (I[:, index] if index < 2 else v)
        check(np.vdot(y, (gen(LINKS) - E * I) @ y), cost * K)
    # Unprepared AC is itself a quarter-turn clock.
    bare = returned(compiled, I[:, 2], 15)
    check([signs(np.stack([detector(1, a, bare)]))[0] for a in "ZY"], [0, 1])
    banks = {
        name: bank(compiled, i, I[:, i] if i < 2 else v, rng)
        for i, name in enumerate(("D", "B", "AC"))
    }
    clocks = np.array([a[1]["ZYX"] for a in banks.values()])
    combined = {}
    for p in (0.25, 0.5, 0.75):
        z, y, x = np.array([p / 2, p / 2, 1 - p]) @ clocks
        assert max(abs(z), abs(y - p), abs(1 - x - p)) < 2 * EPS
        combined[str(p)] = {"phase_visibility": abs(z + 1j * y), "late_action_k": 1 - x}
    local = [masked(compiled, 1 << j, rng) for j in range(4)]
    check(sum(x["work_in_k"] for x in local), 1)
    return {
        "word_visits": len(seq),
        "undo_visits": 3 * len(seq),
        "branches": banks,
        "controls": coherence(compiled, rng),
        "mixtures": combined,
        "single_links": local,
        "angles": angular_survey(seq, rng),
    }


def run():
    receipt = setup()
    rng = np.random.default_rng(SEED)
    idle_hits = idle(2)[1]
    for j in range(8):
        u, fail = idle(j)
        check(fail, idle_hits)
        check(P @ u, 0)
    trials = [entry(code, rng) for code in codes()]
    # Each single-axis report has three possible answers.
    banks = len(trials) * (3 * 9 * 3 + 2 * 2 + 7 * 2)
    assert 3 * banks < FAMILY
    costs = {
        "banks": banks,
        "ready_trials": N * banks,
        "first_misses_if_no_retries": idle_hits,
        "stock_misses": [
            int(rng.negative_binomial(N * banks, min(1, success)))
            for *_, success in receipt["ready"]
        ],
        "AC_launch_misses": int(rng.negative_binomial(N * len(trials) * 9 * 3, 0.5)),
    }
    radius_error = 4 * sqrt(3) * EPS
    phase_error = asin(2 * sqrt(2) * EPS)
    for t in trials:
        t["clock"] = principal(*t["branches"]["D"][1]["ZYX"][:2])
        r = t["angles"]["r"]
        observed = r - radius_error, r + radius_error
        assert 0 < observed[0] < observed[1] < 1
        t["lapse_range"] = [sqrt(1 - x * x) for x in reversed(observed)]
    # Only tests an identified, unaliased static-lapse phase model.
    rate_bounds = [
        [
            (t["clock"] - phase_error) / t["lapse_range"][1],
            (t["clock"] + phase_error) / t["lapse_range"][0],
        ]
        for t in trials
    ]
    assert min(x[1] for x in rate_bounds) < max(x[0] for x in rate_bounds)
    return {
        "registration": receipt,
        "codes_sha256": PIN,
        "seed": SEED,
        "trials_per_axis": N,
        "costs": costs,
        "component_error": 2 * EPS,
        "phase_error": phase_error,
        "radius_error": radius_error,
        "frequency_failure_bound": DELTA,
        "trials": trials,
        "common_rate_required": rate_bounds,
    }


if __name__ == "__main__":
    out = run()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    if parser.parse_args().write:
        (HERE / "phase.json").write_text(json.dumps(out, indent=1) + "\n")
    print([(a["clock"], a["angles"]["r"]) for a in out["trials"]])
