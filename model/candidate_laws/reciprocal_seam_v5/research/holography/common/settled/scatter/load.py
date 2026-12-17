"""Fork 204. Predict the action received by a second neutral from a phase comparison."""

import json
from functools import cache
from hashlib import sha256
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import path

HERE = Path(__file__).parent
K = pi / 4
N = 1 << 22
SEED = 202612171437
PLUS, MINUS = np.array([[1, 1], [1, -1]]) / sqrt(2)
P = np.outer(MINUS, MINUS)
MOVE = path.move(0, 1)
R = path.phase(0)
Q = R + path.phase(1) * 3
PREFIX = {"send": Q + MOVE, "keep": MOVE + Q}
END = MOVE + R
XWORD, XPLUS, XMINUS = path.sky.analysis(2, "X")


def check(a, b):
    assert np.max(abs(np.asarray(a) - np.asarray(b))) < 2e-11


def stock():
    """Recover the independent neutral at Y via a recorded HY transfer."""
    reg = path.checks()
    base = path.p.BASE
    assert reg["ready"][-1][:3] == [path.T, path.H, -2]
    for label in (1, 2, 3):
        hy = path.p.law.Sector([(path.H, path.Y)], {path.H: label, path.Y: 4}, [0])
        assert hy.words[1] == (4, label) and hy.fluxes[1] == (-1,)
        prob = float(abs(hy.evolve(2)[1]) ** 2)
        check(prob, reg["ready"][1][3])
    th = path.p.law.Sector([(path.T, path.H)], {path.T: 0, path.H: 4}, [-2])
    assert th.words[1] == (4, 0) and th.fluxes[1] == (-2,)
    check(abs(th.evolve(2)[1]), 1)
    return {
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "homes": reg["homes"],
        "HY": [base + path.H, base + path.Y],
        "fields": reg["fields"],
        "stock_then_HY_probability": reg["probability"] * prob,
        "HY_probability": prob,
    }


@cache
def apparatus():
    fields = path.hardware()[1]
    sec = path.p.law.Sector(
        path.EDGES,
        {h: 4 * int(h in (path.D, path.T)) for h in path.HOMES},
        fields,
    )
    assert len(sec.words) == 28 and all(list(f) == fields for f in sec.fluxes)
    check(sec.electric, 2 / 108)
    occ = np.array(
        [[w[sec.owners.index(h)] // 4 for h in path.HOMES] for w in sec.words]
    )
    check(occ.sum(axis=1), 2)
    h = [sec._generator([k]) - np.diag(sec.electric) for k in range(7)]
    check(sec._generator([0, 2, 4, 6]) - np.diag(sec.electric), sum(h[::2]))
    return occ, h, [expm(-1j * a) for a in h]


@cache
def walk(word):
    u = np.eye(28)
    for j in word:
        u = apparatus()[2][j] @ u
    return u


def tensor(a, b):
    occ = apparatus()[0]
    return (occ[:, :2] @ a) * (occ[:, 2:4] @ b)


def launch():
    # Start with the additional H neutral at T. No operation on DB.
    occ = apparatus()[0]
    v = occ[:, :2] * occ[:, 7, None]
    v = walk((6, 6, 5, 5, 2, 2)) @ v
    check(v, occ[:, :2] * occ[:, 2, None])
    for row in ((2, 3), (2, 2, 3, 3, 3, 2, 2)):
        v = (walk(row) @ v) * (1 - occ[:, 4, None])
    check(v, np.column_stack([tensor(a, PLUS) for a in np.eye(2)]) / sqrt(2))
    return sqrt(2) * v


def effect(v, values):
    return v.conj().T @ (values[:, None] * v)


def certify():
    occ, h, _ = apparatus()
    price = sum(h[::2]) / (2 * K)
    start = launch()
    check(price @ start, start @ P)
    check(h[2] @ start, 0)
    odd = np.column_stack([tensor(MINUS, PLUS), tensor(PLUS, MINUS)])
    check(walk(MOVE) @ odd, odd @ path.QUARTER)
    check(walk(Q) @ odd, odd @ np.diag([-1j, 1j]))
    check(price @ odd, odd)
    check(walk(Q) @ walk(MOVE) @ start @ PLUS, walk(MOVE) @ start @ PLUS)
    check(abs(path.hardware()[0][0][:2, :2]) ** 2, 0.5)
    score = -(occ[:, 0] - occ[:, 1]) * (occ[:, 2] - occ[:, 3])
    yes = occ[:, XMINUS].sum(axis=1)
    effects = {}
    for name, pre in PREFIX.items():
        send = int(name == "send")
        mid = walk(pre) @ start
        check(mid.conj().T @ price @ mid, P + 0.5 * (np.eye(2) - P))
        phase = walk((2,) * 3) @ mid
        check(effect(phase, score), (2 * send - 1) * P)
        final = walk(END) @ mid
        check(final @ PLUS, start @ PLUS)
        check(final @ MINUS, (-1j if send else 1j) * odd[:, send])
        check(h[2] @ final, 2 * K * send * final @ P)
        check(price @ final, final @ P)
        # Terminal sharp placements coincide even conditional on B versus D.
        check(abs(final) ** 2, abs(tensor(PLUS, PLUS)[:, None]) ** 2)
        held = walk(tuple(XWORD)) @ final
        check(held[yes > 1], 0)
        check(effect(held, yes), send * P)
        # Repeat the AC receiver locally on a fresh source. A fair hidden Q
        # at the midpoint erases the distinguishing phase without a reset.
        alt = walk(tuple(XWORD)) @ walk(END) @ walk(Q) @ mid
        check(effect(alt, yes), (1 - send) * P)
        check((effect(held, yes) + effect(alt, yes)) / 2, P / 2)
        effects[name] = (
            effect(phase, (score == -1)),
            effect(phase, (score == 1)),
            effect(held, yes),
            effect(alt, yes),
        )
    return effects


def source(words, j):
    # Compare a sharp D placement and one selected port of a 64-round word.
    word = ()
    for c in words:
        if (c & 7) < 6:
            word += path.move(*path.PAIRS[c & 7])
        for k in range(4):
            word += path.phase(k) * ((c >> (3 + 2 * k)) & 3)
    v = path.walk(word)[:, 0]
    selected = v[2 * j : 2 * j + 2]
    if j:
        picked = np.zeros(8, complex)
        picked[2 * j : 2 * j + 2] = selected
        route = path.visit(2 * j, 0) * 2 + path.visit(2 * j + 1, 1) * 2
        check(path.walk(route) @ picked, np.r_[selected, np.zeros(6)])
        word += route
    # A separate, original one-neutral comparison on the routed pair.
    direct = path.walk(path.visit(0, 2) * 2 + path.visit(1, 3) * 2 + tuple(XWORD))
    check(direct[XMINUS, :2].conj().T @ direct[XMINUS, :2], P)
    return selected, len(word)


def sample(rng, stock_p, v, effects):
    # Fixed budgets. Only the initial odd-price calibration omits filling AC.
    def value(a):
        return float(np.vdot(v, a @ v).real)

    def trial(probs, load=True):
        mass = value(np.eye(2))
        # Breakdown: stock miss, no selected signal, X+ miss, named outcomes.
        q = 0.5 if load else 1
        p = [1 - stock_p, stock_p * (1 - mass), stock_p * mass * (1 - q)]
        p.extend(stock_p * q * np.array([*probs, mass - sum(probs)]))
        check(sum(p), 1)
        assert min(p) > -1e-11
        return rng.multinomial(N, np.clip(p, 0, 1)).tolist()

    initial = trial([value(P)], load=False)
    results = {}
    for name, (minus, plus, held, alt) in effects.items():
        signs = trial([value(minus), value(plus)])
        # Write the prediction before sampling the AC detector.
        pred = (initial[3] / 2 + signs[4] - signs[3]) / (2 * N)
        observed = trial([value(held)])
        blind = trial([value((held + alt) / 2)])
        results[name] = {
            "negative_positive_zero": signs,
            "prediction_per_offer": pred,
            "AC_odd_even": observed,
            "fair_Q_AC_odd_even": blind,
        }
    return {
        "selected_mass": value(np.eye(2)),
        "selected_odd_mass": value(P),
        "initial_odd_even": initial,
        "settings": results,
    }


def run():
    reg = stock()
    effects = certify()
    raw = (HERE / "receipt.json").read_bytes()
    data = json.loads(raw)
    assert data["registration"]["manifest"] == reg["manifest"]
    codes = data["first_three_word_codes"][0]
    assert len(codes) == 64
    rng = np.random.default_rng(SEED)
    banks = {}
    for name, words, j in (("D", [], 0), ("first_word_XZ", codes, 2)):
        selected, visits = source(words, j)
        res = sample(rng, reg["stock_then_HY_probability"], selected, effects)
        res["pre_load_word_length"] = visits
        banks[name] = res
    # Two initial prices and four each of signed, loaded and phase-blind readings.
    eps = sqrt(log(28 / 1e-6) / (2 * N))
    for bank in banks.values():
        rows = bank["settings"]
        for row in rows.values():
            assert (
                abs(row["AC_odd_even"][3] / N - row["prediction_per_offer"])
                < 2.25 * eps
            )
        assert (
            abs(
                rows["send"]["fair_Q_AC_odd_even"][3]
                - rows["keep"]["fair_Q_AC_odd_even"][3]
            )
            < 2 * N * eps
        )
        assert (
            rows["send"]["AC_odd_even"][3] - rows["keep"]["AC_odd_even"][3]
            > 2 * N * eps
        )
    return {
        "registration": reg,
        "word_sha256": sha256(raw).hexdigest(),
        "seed": SEED,
        "offers_per_bank": N,
        "epsilon": eps,
        "prefixes": PREFIX,
        "end": END,
        "analyzer": XWORD,
        "results": banks,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
