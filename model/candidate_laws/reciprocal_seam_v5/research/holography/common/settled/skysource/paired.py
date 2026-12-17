"""Native paired action and held frame tests on the registered five-bond guide."""

import argparse
import json
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement, product
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ..ports import channel
from ..sky import balls, report, sky, tangent

SEED = 202612171244
N = 1 << 22
HERE = Path(__file__).resolve().parent
K = pi / 4
AXES = "XYZ"
BASIS = tuple(product((0, 1), repeat=2))
COORDS = list(combinations_with_replacement(range(4), 2))
I = np.eye(4)
BELL = np.array([0, 1, -1, 0]) / sqrt(2)
SINGLET = np.outer(BELL, BELL)
TOL = 3e-11


def close(a, b):
    if np.max(abs(np.asarray(a) - np.asarray(b))) > TOL:
        raise AssertionError((a, b))


def rat(x):
    f = F(float(x)).limit_denominator(1 << 22)
    close(float(f), x)
    return str(f)


def wire(v, word):
    # D,B,A,C,H,J and optionally U. Omit common spectator phases.
    for e in word:
        v = channel.apply(v, (e, e + 1), 1, field=int(e == 4))
    return v


def entrance():
    db = sky.registration()
    ports = channel.registration()
    assert (
        db["manifest"] == ports["manifest"] and db["extract"] == ports["sites_sha256"]
    )
    assert ports["rank_field"]["729-731"] == (3, 0)
    setup = report.ready((1, 1))
    for pair in product((1, 2, 3), repeat=2):
        assert report.ready(pair) == setup
    return {
        **{k: db[k] for k in ("homes", "manifest", "extract", "edges")},
        "U": channel.BASE + report.U,
        "spare_setup": setup,
        "ready_on_first_attempt": float(np.prod([v[-1] for v in setup])),
    }


def one(i, j):
    # After the BA exchange, corresponding rails are beside each other.
    out = [0] * 6
    out[2 * i] = 1
    out[2 * j + 1] = 1
    return channel.ket(out)


@cache
def meter():
    # Verify the action by an independent terminal read after the active pulse.
    first, plus, minus = sky.analysis(2, "X")
    other, _, neg = sky.analysis(0, "X")
    branch = np.stack([wire(one(i, j), first) for i, j in BASIS])
    d = np.array([[1, -1], [-1, 1]])
    arm = channel.law.Sector([(0, 1)], {0: 4, 1: 0}, [0])
    close(arm._generator([0]), K * d)
    clicks = np.zeros((2, 4, 4), complex)
    activated = np.zeros((4, 4), complex)
    for seat in plus + minus:
        group = int(seat in minus)
        # Exactly one sharp hit among A,C,H,J. Park it at J on this branch.
        f = tuple(int(j == seat) for j in range(2, 6))
        w = branch[(slice(None), slice(None), slice(None), *f)]
        W = np.stack([w[:, 1, 0], w[:, 0, 1]])
        move = tuple(j for j in range(seat, 5) for _ in (0, 1))
        parked = np.array(
            [wire(np.multiply.outer(ww, channel.ket(f)), move) for ww in w]
        )
        for n in (1, 2):
            trial = np.array([wire(x, (0,) * n) for x in parked])
            read = np.array([wire(x, other) for x in trial])
            neg_rows = []
            for j in neg:
                ix = tuple(int(k in (j, 5)) for k in range(6))
                neg_rows.append(read[(slice(None), *ix)])
            m = np.array(neg_rows)
            counted = m.conj().T @ m
            close(2 * counted, W.conj().T @ d @ W)
            if n == 1:
                clicks[group] += counted
            if group == 0:
                activated += W.conj().T @ d @ W
    # Logical singlet measured by the comparison, never inserted as an action.
    close(clicks[0], SINGLET / 2)
    close(activated, 4 * clicks[0])
    return clicks[0], activated


# U acts on AC. h and g are respectively one and three CH visits,
# immediately followed by the empty-H projection.
def turns():
    return {
        "rest": "",
        "Z+": "hh",
        "Z-": "uuhh",
        "Y-": "uhh",
        "Y+": "uuuhh",
        "X-": "uuhuuguhh",
        "X+": "uuhuuguuuhh",
        "M0": "huh",
        "M1": "uhuh",
        "M2": "uuhuh",
    }


def apply_filter(v, word):
    for ch in word:
        if ch == "u":
            v = wire(v, (2,))
        else:
            v = wire(v, (3,) * (1 if ch == "h" else 3))
            v[:, :, :, :, 1] = 0
    return v


@cache
def filt(word):
    def step(c):
        v = sky.ROOT[:, c].copy()
        for ch in word:
            if ch == "u":
                v = sky.product((2,)) @ v
            else:
                v = sky.product((3,) * (1 if ch == "h" else 3)) @ v
                v[4] = 0
        return v[2:4]

    return np.column_stack((step(2), step(3)))


@cache
def joint(word):
    # Actual stock: one admitted AC, empty DBHJ, one spare U. Both filters
    # use CH in turn. A helper hit terminates the trial with a paid miss.
    cols = []
    for i, j in BASIS:
        v = channel.ket([0, 0, 1 - i, i, 0, 0, 1])
        v = wire(apply_filter(v, word), sky.ROUTE)
        # U to C, then choose the second input. Z poles suffice for a
        # linear map check. Other inputs use the same AC preparation.
        v = channel.apply(v, (3, 6), 2)
        if j == 0:
            v = wire(v, (2, 2))
        v = wire(apply_filter(v, word), (1, 1))
        cols.append([np.vdot(one(a, b), v[..., 0]) for a, b in BASIS])
        close(sum(abs(x) ** 2 for x in cols[-1]), np.vdot(v, v))
    J = np.asarray(cols).T
    want = np.kron(filt(word), filt(word))
    phase = np.vdot(want, J) / np.vdot(want, want)
    close(abs(phase), 1)
    close(J, phase * want)
    return J


def normal(M):
    H = M.conj().T @ M
    d = abs(np.linalg.det(M))
    n = np.array([np.trace(H @ a).real / (2 * d) for a in (sky.EYE, *sky.PAULI)])
    close(n[0] ** 2 - n[1:] @ n[1:], 1)
    assert np.linalg.eigvalsh(H).max() < 1 + TOL
    return n, d


def prep(u):
    # Launch a signed pole, or a fair mixture of Z poles for the remainder.
    v = np.asarray(u)
    assert abs(v).sum() <= 1 + TOL
    m = (1 - abs(v).sum()) * sky.EYE / 2
    for axis, x in zip(AXES, v, strict=True):
        if x:
            a = sky.prepare(axis, 1 if x > 0 else -1)[2:4]
            m = m + abs(x) * np.outer(a, a.conj())
    close(2 * m, sky.EYE + np.einsum("i,ijk->jk", v, sky.PAULI))
    return m


def measure(word, q, u, sign, marked=False, one_sided=False):
    a, b = prep(u), prep(sign * np.asarray(u))
    M = filt(word)
    n, d = normal(M)
    P = np.eye(2) if one_sided else M
    ps = np.trace(M @ a @ M.conj().T).real
    pp = np.trace(P @ b @ P.conj().T).real
    close(ps, d * (n[0] + n[1:] @ u))
    J = np.kron(M, P) if one_sided else joint(word)
    Y = J @ np.kron(a, b) @ J.conj().T
    close(np.trace(Y), ps * pp)
    if marked:
        Y = np.diag(np.diag(Y))
    hit, work = meter()
    counts = q * np.trace(hit @ Y).real
    action = q * np.trace(work @ Y).real
    close(action, 4 * counts)
    success = q * ps * pp
    if not marked and not one_sided:
        close(action, q * d * d * (1 - sign * (np.asarray(u) @ u)) / 2)
    raw = np.array([1 - q, q * (1 - ps), q * ps * (1 - pp), success - counts, counts])
    close(raw.sum(), 1)
    assert min(raw) > -TOL
    return np.maximum(raw, 0), action / d**2, success / d**2


@cache
def spectrum():
    # Independent 15-word generator, including the spectator electric term.
    edges = sky.registration()["edges"]
    sec = channel.law.Sector(
        list(zip(sky.HOMES[:-1], sky.HOMES[1:], strict=True)),
        {h: 4 * int(i < 2) for i, h in enumerate(sky.HOMES)},
        [w[1] for w in edges],
    )
    assert len(sec.words) == 15
    close(sec.electric, 1 / 108)
    G = (sec._generator([0, 2]) - np.eye(15) / 108) / (2 * K)
    close(G @ G @ G, 3 * G @ G - 2 * G)
    indices = []
    for i, j in BASIS:
        entries = {h: 4 * int(k in (2 * i, 2 * j + 1)) for k, h in enumerate(sky.HOMES)}
        indices.append(sec.words.index(tuple(entries[h] for h in sec.owners)))
    # One simultaneous exposure and two terminal exchange-sign readings.
    first, yes, no = sky.analysis(2, "X")
    second, plus, minus = sky.analysis(0, "X")
    initial = np.stack([wire(one(i, j), (0, 2) + first) for i, j in BASIS])
    events = np.zeros((2, 2, 4, 4), complex)
    for slot in yes + no:
        # With one sharp hit, park it at J and clear A,C.
        f = tuple(int(j == slot) for j in range(2, 6))
        vec = initial[(slice(None), slice(None), slice(None), *f)]
        shift = tuple(j for j in range(slot, 5) for _ in (0, 1))
        v = np.array(
            [wire(np.multiply.outer(w, channel.ket(f)), shift + second) for w in vec]
        )
        for sign, bins in enumerate((plus, minus)):
            for pos in bins:
                ix = tuple(int(k in (pos, 5)) for k in range(6))
                amplitudes = v[(slice(None), *ix)]
                events[int(slot in no), sign] += np.outer(amplitudes.conj(), amplitudes)
    # Two or zero in the first pair means equal labels on both pairs.
    events[0, 0] += I - events.sum(axis=(0, 1))
    middle = events[0, 1] + events[1, 0]
    upper = events[1, 1]
    close(middle, (2 * G - G @ G)[np.ix_(indices, indices)])
    close(upper, ((G @ G - G) / 2)[np.ix_(indices, indices)])
    close(2 * middle + 4 * upper, 2 * G[np.ix_(indices, indices)])
    close(middle, SINGLET)
    close(2 * middle, meter()[1])
    return events.reshape((4, 4, 4))


def read_lines(word, q, u, sign, marked=False):
    J = joint(word)
    M = filt(word)
    n, d = normal(M)
    v = sign * np.asarray(u)
    both = J @ np.kron(prep(u), prep(v)) @ J.conj().T
    if marked:
        both = np.diag(np.diag(both))
    line = q * np.einsum("kij,ji->k", spectrum(), both).real
    ps = d * (n[0] + n[1:] @ u)
    pp = d * (n[0] + n[1:] @ v)
    out = np.r_[1 - q, q * (1 - ps), q * ps * (1 - pp), line]
    assert min(out) > -TOL
    close(out.sum(), 1)
    raw, action, success = measure(word, q, u, sign, marked=marked)
    close(raw[:3], out[:3])
    close(2 * line[1:3].sum() / d**2, action)
    close(line.sum() / d**2, success)
    return np.maximum(out, 0)


@cache
def inferred(word):
    # Calibrate using just the admitted rates on six signed poles.
    M = filt(word)
    yields = np.array(
        [
            [np.linalg.norm(M @ sky.prepare(a, s)[2:4]) ** 2 for s in (1, -1)]
            for a in AXES
        ]
    )
    g = yields[0].mean()
    xyz = (yields[:, 0] - yields[:, 1]) / 2
    close(yields.mean(axis=1), g)
    det = sqrt(g * g - xyz @ xyz)
    n = np.r_[g, xyz] / det
    pred, d = normal(M)
    close(pred, n)
    close(d, det)
    return n, det, yields


def compare(word, q, u, marked=False):
    _, d, _ = inferred(word)
    aligned, opposite = (read_lines(word, q, u, s, marked) for s in (1, -1))
    sub = (aligned - opposite)[3:] / d**2
    score = 2 * sub[1:3].sum()
    total = score + 4 * sub[3]
    return np.array(
        [score, total, aligned[3:].sum() / d**2, 2 * aligned[4:6].sum() / d**2]
    )


def design(n):
    return np.array([(2 if a != b else 1) * n[a] * n[b] for a, b in COORDS])


def rows(n):
    return [rat(x) for x in n]


def frame_sets():
    for name, m, j in (("OPH", 2, 2), ("gentle", 3, 4)):
        bank = [np.array([1.0, 0, 0, 0])]
        for axis in np.eye(3):
            for sign in (1, -1):
                bank.append(np.r_[m * m + 1, 2 * m * sign * axis] / (m * m - 1))
        for axes in ([1, 1, 0], [1, 0, 1], [0, 1, 1]):
            bank.append(np.r_[j * j + 2, 2 * j * np.array(axes)] / (j * j - 2))
        yield name, np.array(bank)


def audit_frames():
    ns = np.array([inferred(w)[0] for w in turns().values()])
    A = np.stack([design(n) for n in ns])
    assert np.linalg.matrix_rank(A) == 10
    q, r = 0.5, 0.75
    y = np.stack([compare(w, q, [0, 0, r]) for w in turns().values()])
    tensor = np.linalg.solve(A, y)
    close(tensor[:, 0], q * r**2 * np.array([-1, 0, 0, 0, 1, 0, 0, 1, 0, 1]))
    j = np.array([1.0, 0, 0, r])
    close(tensor[:, 2], q * np.array([j[a] * j[b] for a, b in COORDS]))
    predictions = {}
    for name, normals in frame_sets():
        held = []
        for n in normals:
            p = design(n) @ tensor
            close(p[0], -q * r**2)
            close(p[2], q * (j @ n) ** 2)
            # Ideal determinant-one lifts, separate from the native filters.
            boost = (
                (n[0] + 1) * sky.EYE + np.einsum("i,ijk->jk", n[1:], sky.PAULI)
            ) / sqrt(2 * (n[0] + 1))
            H = np.kron(boost, boost)
            blocks = []
            for sign in (1, -1):
                v = H @ np.kron(prep([0, 0, r]), prep([0, 0, sign * r])) @ H.conj().T
                blocks.append(q * np.einsum("kij,ji->k", spectrum(), v).real)
            close(2 * (blocks[0][1:3] - blocks[1][1:3]).sum(), p[0])
            close(blocks[0].sum(), p[2])
            full = np.dot(blocks[0] - blocks[1], [0, 2, 2, 4])
            held.append(
                {
                    "n": rows(n),
                    "middle": rat(p[0]),
                    "pair_product": rat(p[2]),
                    "full_from_first_ten": rat(p[1]),
                    "full_from_positive_boost": rat(full),
                }
            )
        predictions[name] = held
    return {
        "order": COORDS,
        "coefficients": [rows(a) for a in tensor.T],
        "norm_inf_inverse": rat(np.linalg.norm(np.linalg.inv(A), ord=np.inf)),
        "predictions": predictions,
    }


def reference_trials():
    rng = np.random.default_rng(SEED)
    banks = {}
    q = 0.5
    u = [0.0, 0.0, 0.75]
    # Each run keeps all seven categories and the combined middle line.
    words = {**turns(), "rotate": "u", "tilt": "guh", "M3": "uuuhuh"}
    ntests = len(words) * 2 * 8
    L = log(2 * ntests * 1e6)
    for name, word in words.items():
        n, d, cal = inferred(word)
        record = {
            "word": word,
            "n": rows(n),
            "d": rat(d),
            "inverse_pair_gain": rat(1 / d**2),
            "pole_acceptances": rows(cal.ravel()),
        }
        mean = 0
        error = 0
        for label, s in (("parallel", 1), ("opposite", -1)):
            probs = read_lines(word, q, u, s)
            counts = rng.multinomial(N, probs)
            p = np.r_[probs, probs[4:6].sum()]
            draws = np.r_[counts, counts[4:6].sum()]
            eps = np.sqrt(2 * p * np.maximum(1 - p, 0) * L / N) + 2 * L / (3 * N)
            assert (abs(draws / N - p) <= eps).all()
            record[label] = {
                "probabilities": rows(probs),
                "counts": counts.tolist(),
                "corrected_middle_k": rat(2 * p[-1] / d**2),
            }
            mean += s * 2 * draws[-1] / (N * d**2)
            error += 2 * eps[-1] / d**2
        record["contrast_sample_k"] = mean
        record["simultaneous_bound_k"] = error
        record["scores"] = rows(compare(word, q, u))
        record["marked_middle_k"] = rat(compare(word, q, u, True)[0])
        record["one_filter_middle_k"] = rat(
            d
            * (
                measure(word, q, u, 1, one_sided=True)[1]
                - measure(word, q, u, -1, one_sided=True)[1]
            )
        )
        close(compare(word, q, u)[0], -9 / 32)
        assert abs(mean + 9 / 32) < error
        banks[name] = record
    return banks


def moving_tests():
    q0 = F(1, 2)
    zero = F(0)
    z = F(3, 4)
    _, _, _, e0, _ = tangent.counts(q0, zero, zero, z)
    base = [zero, zero, z]
    checks = []
    for q, u in [
        (q0, base),
        (q0, [zero, zero, F(7, 8)]),
        (q0, [zero, zero, F(19, 32)]),
        (F(3, 8), base),
        (F(5, 8), base),
        (q0, [F(1, 16), zero, z]),
        (q0, [zero, F(-1, 16), z]),
        (q0, [F(1, 4), F(-1, 4), F(1, 4)]),
    ]:
        R = np.array(list(map(float, u)))
        _, _, _, edge, slack = tangent.counts(q, *u)
        results = []
        signed = {}
        for label, word in turns().items():
            results.append(compare(word, float(q), R)[0])
            signed[label] = {
                "parallel": rows(read_lines(word, float(q), R, 1)),
                "opposite": rows(read_lines(word, float(q), R, -1)),
            }
        score = rat(results[0])
        close(results, results[0])
        assert F(score) + F(9, 32) + (edge - e0) == -slack
        # Known pole preparation reversal vs a blind rail swap on the pilot.
        cov = prep(R)
        pilot = sky.PAULI[0] @ cov @ sky.PAULI[0]
        pilot0 = prep([0, 0, 0.75])
        delta0 = pilot0 - sky.PAULI[0] @ pilot0 @ sky.PAULI[0]
        single_line = 2 * (spectrum()[1] + spectrum()[2])
        blind = float(q) * np.trace(single_line @ np.kron(cov, cov - pilot)).real
        held = float(q) * np.trace(single_line @ np.kron(cov, delta0)).real
        close(blind, -float(q) * sum(R[1:] ** 2))
        close(held, -float(q) * 0.75 * R[2])
        checks.append(
            {
                "q": str(q),
                "u": list(map(str, u)),
                "score": score,
                "blind_rail_swap": rat(blind),
                "held_probe": rat(held),
                "receiver_edge_change_bits": str(edge - e0),
                "unused_bits": str(slack),
                "outcomes": signed,
            }
        )
    # The fixed-volume launch slope follows from the separate survey condition.
    from math import asin

    c = asin(0.75)
    dz = 3 * sqrt(1 - 0.75**2) * balls.cap(c) / (4 * 0.5 * 0.75**2)
    expected = balls.slope(0.75)["entropy_slope"]
    action_slope = 9 / 16 - 3 * dz / 4
    assert abs(log(2) * action_slope - expected) < 1e-8
    return {
        "held": checks,
        "fixed_volume": {
            "dz_per_dp": dz,
            "action_k_per_p": action_slope,
            "entropy_nats_per_p": expected,
            "held_pilot_k_per_p": 9 / 16 - 3 * dz / 8,
        },
    }


def run():
    return {
        "registration": entrance(),
        "common_active_field_phase": "1/108",
        "categories": [
            "BD blank",
            "signal failed",
            "probe failed",
            "++",
            "+-",
            "-+",
            "--",
        ],
        "scores": [
            "middle parallel minus opposite",
            "whole parallel minus opposite",
            "parallel incidence",
            "parallel middle",
        ],
        "pole_order": ["X+", "X-", "Y+", "Y-", "Z+", "Z-"],
        "seed": SEED,
        "trials_per_bank": N,
        "native": reference_trials(),
        "frames": audit_frames(),
        "movement": moving_tests(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    receipt = run()
    if parser.parse_args().write:
        (HERE / "result.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(receipt["movement"]["fixed_volume"])
