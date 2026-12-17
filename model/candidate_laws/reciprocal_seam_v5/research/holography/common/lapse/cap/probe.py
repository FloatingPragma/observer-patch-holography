"""Recover a stationary modular reference at each home from one extra local question."""

import json
from math import exp
from pathlib import Path

import numpy as np
from flint import acb, acb_mat, arb, arb_mat, ctx, fmpq_mat

from ...calibration import design
from ...calibration.ranks import realify
from ...calibration.single import panel
from ...contraction import survey

HERE = Path(__file__).resolve().parent
N = 15
I = range(N)
TRAIN = tuple(range(64))
HELD = (89, 101)
STOPS = TRAIN + HELD
FIELDS = (347, 346, 341, 340)
TRIALS = 2**50
EPS = 1.2e-7
SEED = 202612170958


def floats(a):
    return np.array([[float(x) for x in row] for row in a.tolist()])


def fixed_order(homes, order, omit):
    # Exact Gaussian dyadics. Each tree edge is used only once.
    u = np.eye(N, dtype=complex)
    for k, (_, a, b) in enumerate(order):
        if k not in omit:
            i, j = homes.index(a), homes.index(b)
            u[[i, j]] = np.array([[1 - 1j, 1 + 1j], [1 + 1j, 1 - 1j]]) @ u[[i, j]] / 2
    assert np.max(abs(u.conj().T @ u - np.eye(N))) == 0
    assert np.trace(u) == (7 - 27j) / 4
    return u


def check_fields(reg, words, omit, U):
    """Replay both tag contrasts on physical sectors of the same field preparations."""
    info = survey.region(reg, ("audit", omit, 1113, 1, 1113))
    sites = reg["sites"]
    # Tag injected inside at 1113. The charged control reads the same sector's
    # return conditioned on starting the list with the tag at 796.
    i = sites.index(796)
    out = []
    start = sites.index(1113)
    for k in FIELDS:
        W = survey.physical(info, words[k], 0)
        assert np.max(abs(W / W[0, 0] - U / U[0, 0])) < 1e-12
        M = survey.physical(info, words[k], -4)
        assert abs(M[i, start]) ** 2 > 1e-3
        out.append(float(abs(M[i, i]) ** 2))
    assert abs(out[0] - out[1]) < 1e-12 and abs(out[2] - out[3]) < 1e-12
    assert out[2] - out[0] > 0.001
    return out


def invisible_pair(U, homes):
    # K contains exactly the modes with imaginary part -3/4.
    def exact(m):
        scaled = 64 * m
        assert np.all(scaled.real == np.round(scaled.real)) and np.all(
            scaled.imag == np.round(scaled.imag)
        )
        return realify(scaled)

    I0 = np.eye(N)
    k = exact((U - U.conj().T) / (2j) + 0.75 * I0)
    kernel, n = k.nullspace()
    assert n == 4
    B = fmpq_mat([[kernel[i, j] for j in range(n)] for i in range(2 * N)])
    P = B * (B.transpose() * B).inv() * B.transpose()
    D = fmpq_mat(exact(U + 0.75j * I0)) * P / 64
    assert D * D == P * 7 / 16 and D.transpose() == D and sum(D[i, i] for i in I) == 0
    return {str(s): [str(P[i, i]), str(D[i, i])] for i, s in enumerate(homes)}


def hit_clock(ph, W, homes, omit):
    """One extra winding on one mode, two on another. T follows from the uniform hit."""
    m = 7 if omit == (0, 6) else 11
    lifted = [a + arb.pi() * 2 * (2 * (i == 8) + (i == m)) for i, a in enumerate(ph)]
    assert abs(sum(ph) + 5 * arb.pi()) < arb("1e-45")
    assert sum(ph) < 0 and sum(lifted) > 0 and lifted[0] < 0

    def mass(t):
        return sum((-x * t).exp() for x in lifted) - N

    lo, hi = arb(1) / 64, arb(1) / 16
    assert mass(lo) < 0 < mass(hi)
    for _ in range(100):
        t = (lo + hi) / 2
        if mass(t) < 0:
            lo = t
        else:
            assert mass(t) > 0
            hi = t
    t = lo.union(hi)
    r = [(-x * t).exp() / N for x in lifted]
    S = [i for i in I if homes[i] != 1105]
    H = arb_mat([[W[i, j] for i in S] for j in range(14)])
    w = H.inv() * arb_mat([[x] for x in r[:14]])
    assert min(w.entries()) > arb("0.008")
    p = arb_mat([[0 if i not in S else w[S.index(i), 0]] for i in I])
    assert all(
        (x - y).contains(0)
        for x, y in zip((W.transpose() * p).entries(), r, strict=True)
    )
    assert sum(p.entries()).contains(1)
    return (
        r,
        np.r_[floats(p)[:, 0], np.zeros(N)],
        {
            "duration": float(1 / t),
            "lift_1": m,
            "lift_2": 8,
            "min_weight": float(min(w.entries())),
        },
    )


def references(U, homes, omit):
    k = homes.index(1115)
    ph, _, A, J, _ = design.weights(acb_mat(U.tolist()), k)
    assert all(A[i, j] > 0 for i in I for j in I)
    assert ph[12] < 0 < ph[14] and abs(ph[13]) < arb("1e-45")
    W = arb_mat([[A[i, j] for i in I] for j in I])
    # Uniform mode and I/15 have exactly equal diagonals. A minor gives rank 14.
    assert (
        abs(
            arb_mat([[W[i, j] for j in range(14)] for i in I if homes[i] != 1105]).det()
        )
        > 0
    )
    probs = {}
    for tag, t in (("flow", 64), ("slower", 128), ("degenerate", 64)):
        weights = [(-p / t).exp() for p in ph]
        r = [x / sum(weights) for x in weights]
        if tag == "degenerate":
            diff = r[0] - r[13]
            r = [x + diff * ((i == 13) - arb(1) / N) for i, x in enumerate(r)]
            assert (r[13] - r[0]).contains(0)
        mix = J * arb_mat([[x] for x in r])
        assert min(mix.entries()) > arb("0.01")
        assert (A * mix).contains(arb_mat([[x] for x in r]))
        probs[tag] = (r, floats(mix)[:, 0])
    assert all(
        abs(sum((probs["flow"][0][i] - probs["degenerate"][0][i]) * W[j, i] for i in I))
        < arb("1e-40")
        for j in I
    )
    r, p, branch = hit_clock(ph, W, homes, omit)
    probs["hits"] = (r, p)
    return ph, W, probs, branch


def local(ph, W, i):
    """An unread yes/no at the same site, then an unmonitored return."""
    w = [W[i, j] for j in I]
    responses = []
    for n in STOPS:
        phase = [acb(0, t * n).exp() for t in ph]
        u = sum(q * z for q, z in zip(w, phase, strict=True))
        responses.append(
            [
                q * (1 + 2 * abs(u) ** 2 - 2 * (u.conjugate() * z).real)
                for q, z in zip(w, phase, strict=True)
            ]
        )
    assert abs(arb_mat([[1] * N] + responses[:14]).det()) > 0
    train = arb_mat([[1] * N] + responses[: len(TRAIN)])
    tests = arb_mat(responses[len(TRAIN) :])
    inv = (train.transpose() * train).inv() * train.transpose()
    forecast = tests * inv

    def norm(m):
        return max(sum(abs(x) for x in row[1:]) for row in m.tolist())

    assert norm(inv) < 700 and norm(forecast) < 6
    return arb_mat(responses), inv, forecast


def produce(U, mark, p, waits):
    """Physical preparation using only hit mixtures, an unread mark and free waits."""
    Z = np.linalg.matrix_power(U, 5)
    rho = (Z * p[N:]) @ Z.conj().T
    rho[mark, :mark] = rho[mark, mark + 1 :] = 0
    rho[:mark, mark] = rho[mark + 1 :, mark] = 0
    rho += (Z * p[:N]) @ Z.conj().T
    for m, a, b, c in waits:
        V = np.linalg.matrix_power(U, m)
        tmp = V @ rho @ V.conj().T
        rho = a * rho + b * tmp + c * (U @ tmp @ U.conj().T)
    return rho


def sample(rng, rho, at, powers):
    rho = rho.copy()
    rho[at, :at] = rho[at, at + 1 :] = 0
    rho[:at, at] = rho[at + 1 :, at] = 0
    p = np.array([(v[at] @ rho @ v[at].conj()).real for v in powers])
    counts = rng.binomial(TRIALS, p)
    return p, counts


def experiment(omit, rng):
    reg, words, arch = survey.response.load()
    assert arch == 340 and reg["sha256"] == panel.PIN
    homes = reg["sites"]
    U = fixed_order(homes, reg["order"], omit)
    active = check_fields(reg, words, omit, U)
    ph, W, refs, branch = references(U, homes, omit)
    waits = design.waits(ph)
    prepared = {
        tag: produce(U, homes.index(1115), p, waits) for tag, (_, p) in refs.items()
    }
    powers = [np.linalg.matrix_power(U, n) for n in STOPS]
    logs = {}
    bounds = {
        "max_modal_error": 0,
        "max_held_error": 0,
        "min_pair_gap": 1,
        "min_one_read_gap": 1,
    }
    periods = {tag: [] for tag in ("flow", "slower", "hits")}
    for i, s in enumerate(homes):
        matrix, inv, forecast = local(ph, W, i)
        logs[str(s)] = {}
        reads = {}
        for tag, (r, _) in refs.items():
            freq, counts = sample(rng, prepared[tag], i, powers)
            ideal = matrix * arb_mat([[x] for x in r])
            assert all(
                abs(a - b) < arb("1e-11")
                for a, b in zip(ideal.entries(), freq, strict=True)
            )
            vals = counts / TRIALS
            assert np.max(abs(freq - vals)) < EPS
            data = arb_mat(
                [[arb(1)]] + [[arb(int(x)) / TRIALS] for x in counts[: len(TRAIN)]]
            )
            est = (inv * data).entries()
            pred = (forecast * data).entries()
            me = max(abs(a - b) for a, b in zip(est, r, strict=True))
            he = max(abs(a - b) for a, b in zip(pred, vals[-2:], strict=True))
            assert me < 700 * EPS and he < 7 * EPS
            bounds["max_modal_error"] = max(bounds["max_modal_error"], float(me))
            bounds["max_held_error"] = max(bounds["max_held_error"], float(he))
            logs[str(s)][tag] = counts.tolist()
            reads[tag] = freq
            if tag in periods:
                # Both endpoint modes keep their principal angles in all three lifts.
                e = 700 * EPS
                lo = (ph[-1] - ph[0]) / ((est[0] + e) / (est[-1] - e)).log()
                hi = (ph[-1] - ph[0]) / ((est[0] - e) / (est[-1] + e)).log()
                periods[tag].append([float(lo), float(hi)])
        gap = abs(reads["flow"] - reads["degenerate"])
        assert gap[0] < 1e-11 and max(gap) > 5e-5
        bounds["min_pair_gap"] = min(bounds["min_pair_gap"], float(max(gap)))
        if s in (790, 1114, 1118):
            assert gap[1] > 1e-4
            bounds["min_one_read_gap"] = min(bounds["min_one_read_gap"], float(gap[1]))
    return {
        "omitted": omit,
        "pair": invisible_pair(U, homes) if omit == (0, 6) else None,
        "branch": branch,
        "colour_trace": [U.trace().real.item(), U.trace().imag.item()],
        "charged_control_at_796": active,
        "bounds": bounds,
        "period_envelopes": {
            k: [min(a for a, b in v), max(b for a, b in v)] for k, v in periods.items()
        },
        "max_free_wait": sum(r[0] + 1 for r in waits),
        "mix": {tag: p.tolist() for tag, (_, p) in refs.items()},
        "counts": logs,
    }


def evaluate():
    panel.load()
    rng = np.random.default_rng(SEED)
    with ctx.workprec(200):
        data = [experiment(omit, rng) for omit in ((0, 3), (0, 6))]
    n = 2 * N * 4 * len(STOPS)
    failure = 2 * n * exp(-2 * TRIALS * (EPS - 1e-11) ** 2)
    assert failure < 1e-9
    return {
        "manifest": panel.PIN,
        "seed": SEED,
        "N": TRIALS,
        "readings": n,
        "tolerance": EPS,
        "failure_bound": failure,
        "stops": STOPS,
        "fields": FIELDS,
        "trees": data,
    }


if __name__ == "__main__":
    result = evaluate()
    (HERE / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    for item in result["trees"]:
        print({k: v for k, v in item.items() if k not in ("counts", "mix")})
