"""Two calibrated readers with independently shuffled outputs on the oriented cycle."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import permutations
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
I = np.eye(3)
IDX = np.arange(3)
W = np.exp(2j * np.pi / 3)
CABLES = list(permutations(range(3)))
SHOTS = 2**19
SEED = 79044096602096


def check(a, b):
    np.testing.assert_allclose(a, b, atol=1e-12, rtol=0)


def compare(words, d, route, target):
    """Replay the signed transpositions, including the terminal swap control."""
    orders = []
    for row in words:
        s, f = row["stocks"].copy(), row["field"].copy()
        for a, b in route:
            assert {s[a], s[b]} <= {0, 5}
            f[d["links"].index([a, b])] += 3 * (int(s[a] == 5) - int(s[b] == 5))
            s[a], s[b] = s[b], s[a]
        orders.append(target.index(dict(stocks=s, field=f)))
    assert sorted(orders) == [0, 1, 2]
    return I[:, orders]


def operators(R, delta):
    """Count all ports. Bypass the cycle calls to obtain the pilot."""
    z = np.exp(1j * float(delta))
    panels = [(I + (z * W**(-j) * R + z.conjugate() * W**j * R.T) / sqrt(2))
              / sqrt(6) for j in range(3)]
    check(sum(A.conj().T @ A for A in panels), I)
    return panels


def pilot(delta):
    return np.array([abs(A[0, 0])**2 for A in operators(I, delta)])


def read(p):
    """Canonical column order is bright, dim, intermediate for the signed setting."""
    order = np.argsort(-p)[[0, 2, 1]]
    b = p[order]
    return order, np.array([np.roll(b, k) for k in range(3)])


def joint(source, receiver, bridge):
    # Equal random address, averaged after the run. The first output remains a record.
    return np.array([[sum(np.linalg.norm(B @ T @ A)**2 for T in bridge) / 3
                      for B in receiver] for A in source])


def recover(x, y, j):
    i, P = read(x)
    h, Q = read(y)
    D = np.linalg.solve(P.T, j[np.ix_(i, h)]) @ np.linalg.inv(Q)
    return i, h, D


def score(x, y, j, target, eps, rad):
    # W_ab scores an individual recorded port pair. Variation distance for
    # a product row is at most eps + eps, by coupling the two pilots.
    i, P = read(x)
    h, Q = read(y)
    weight = np.linalg.solve(P, target) @ np.linalg.inv(Q.T)
    estimate = np.sum(weight * j[np.ix_(i, h)])
    halfwidth = np.ptp(weight) * (2*eps + rad)
    return dict(raw=estimate, radius=halfwidth,
                interval=[max(0., estimate-halfwidth), min(1., estimate+halfwidth)])


def run():
    folder = HERE.parent
    raw = (folder / "tours.json").read_bytes()
    d = json.loads(raw)
    landmark = json.loads((folder / "landmarks" / "landmarks.json").read_bytes())
    assert landmark["tours_sha256"] == sha256(raw).hexdigest()
    assert landmark["manifest_sha256"] == d["manifest_sha256"]
    assert landmark["component_id"] == SEED
    assert [r["archive_thirds"] for r in d["A"]["contacts"]] == [0, 0, 3, 0, 0, 0]
    data, w = d["checks"]["charged"], d["words"]
    a = [row["base"] for row in data]
    b = [row["after_cycle_and_delivery"] for row in data]
    b = b[-1:] + b[:-1]
    R = compare(a, d, w["cycle"], a)
    S = compare(b, d, w["receiver_cycle"], b)
    T = compare(a, d, w["deliver"], b)
    F = compare(b, d, w["receiver_cycle"][:3], b)
    check(R, I[:, [1, 2, 0]])
    check(T @ R, S @ T)
    check(F, I[:, [0, 2, 1]])
    changes = data[0]["changes"]
    angles = [Fraction(int(np.dot(changes["A"][0], changes[ref][0])), 54)
              for ref in ("B", "B_neutral_reference")]
    assert angles == [Fraction(-2, 9), Fraction(-1, 6)]
    A = operators(R, angles[0])
    B = operators(S, angles[1])
    x, y = map(pilot, angles)
    # Fixed index assumptions are never passed to the inference function.
    for p in (x, y):
        check(read(p)[0], IDX)
    tags = W**(-np.outer(IDX, IDX)) / sqrt(3)
    for ops, p in ((A, x), (B, y)):
        check(np.stack([np.linalg.norm(M @ tags, axis=0)**2 for M in ops], axis=1),
              read(p)[1])
    # Six pilot frequencies and two bounded scores per channel.
    rng = np.random.default_rng(SEED)
    channels = dict(delivery=([T], I), transposition=([F @ T], F),
                    location_copy=([np.diag(e) @ T for e in I], np.ones((3, 3))/3))
    alpha = 0.01
    rad = sqrt(log(2 * (6 + 2*len(channels)) / alpha) / (2 * SHOTS))
    u, v = CABLES[4], CABLES[1]
    pilots = [rng.multinomial(SHOTS, p[list(c)]) for p, c in ((x, u), (y, v))]
    X, Y = [counts/SHOTS for counts in pilots]
    assert min(np.diff(np.sort(p)).min() for p in (X, Y)) > 2*rad
    output = {}
    for name, (bridge, target) in channels.items():
        check(sum(K.T @ K for K in bridge), I)
        J = joint(A, B, bridge)
        check(J.sum(axis=0), np.ones(3)/3)
        check(J.sum(axis=1), np.ones(3)/3)
        for s in CABLES:
            for t in CABLES:
                i, h, D = recover(x[list(s)], y[list(t)], J[np.ix_(s, t)])
                check(np.array(s)[i], IDX)
                check(np.array(t)[h], IDX)
                check(D, target/3)
        counts = rng.multinomial(SHOTS, J[np.ix_(u, v)].ravel()).reshape(3, 3)
        scores = {}
        for key, event in (("same", I), ("reflected", F)):
            s = score(X, Y, counts/SHOTS, event, rad, rad)
            truth = np.sum(event * target) / 3
            assert s["interval"][0] <= truth <= s["interval"][1]
            scores[key] = s
        output[name] = dict(joint=J, aligned_agreement=np.trace(J),
                            recovered_conditional=3*D, raw_counts=counts, scores=scores)
    # A supplied phase ramp maps k to k+1. Unlike the three native comparisons,
    # the resulting transition table detects a reversed row/column convention.
    ramp = np.diag(W**(-IDX))
    asymmetric = joint(A, B, [ramp @ T])
    for s in CABLES:
        for t in CABLES:
            _, _, recovered = recover(x[list(s)], y[list(t)], asymmetric[np.ix_(s, t)])
            check(3*recovered, np.roll(I, 1, axis=1))
    # Without a signed phase the bypass pilot cannot orient both dimmer leads.
    check(pilot(0)[1], pilot(0)[2])
    assert np.ptp(np.sort(x)) > .9
    return dict(manifest_sha256=d["manifest_sha256"], tours_sha256=sha256(raw).hexdigest(),
                component_id=SEED, angles=list(map(str, angles)),
                probabilities=[x, y], cable_pairs=len(CABLES)**2, shots_per_panel=SHOTS,
                seeded_illustration=SEED, raw_pilot_counts=pilots, cable_orders=[u, v],
                synthetic_shift=3*recovered, error_probability=alpha, frequency_radius=rad,
                tests=output)


def rounded(v):
    if isinstance(v, dict):
        return {k: rounded(t) for k, t in v.items()}
    if isinstance(v, (np.ndarray, tuple, list)):
        return [rounded(t) for t in v]
    if isinstance(v, (float, np.floating)):
        return round(v, 12)
    return int(v) if isinstance(v, np.integer) else v


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    receipt = json.dumps(rounded(run()), indent=2, allow_nan=False) + "\n"
    if parser.parse_args().verify:
        if receipt != (HERE / "readings.json").read_text():
            raise SystemExit("Registration receipt mismatch")
        print("All cable permutations, delivery, reflection and location copy verified")
    else:
        print(receipt, end="")
