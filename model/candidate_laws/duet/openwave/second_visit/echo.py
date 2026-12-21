"""Second visit after refund. Full 3 by 5 hand pair, every loss included."""

from copy import deepcopy
from itertools import product
import json
from math import pi, sqrt
from pathlib import Path
import numpy as np
from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch, event, pair_branches
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
E = np.eye(5, dtype=complex)
PAIR = np.kron(E[:, :3], E)


def check(a, b):
    np.testing.assert_allclose(a, b, atol=2e-12, rtol=0)


def ray(x):
    return np.outer(x, x.conj())


def filters(sim, h):
    return sim.readiness_amplitudes(sim.store_levels(h))[1]


def load_maps(sim, op):
    """Both ready filters are already included in the incoming ledger."""
    branches, _ = pair_branches(sim, op)
    ready = np.kron(filters(sim, 0)[0], filters(sim, 6)[0])
    return [(k[-1], m / ready[None, :]) for k, m in branches.items() if k[:2] == (0, 0)]


def refund(sign):
    load = np.ones(20, int)
    load[0] += sign
    load[[1, 4, 15, 16]] -= sign
    sim = law.ExponentialRepair(load, *law.graph())
    sim.reserve2[:] = 6
    sim.reserve2[[0, 6]] = 7
    sim.energy2 = sim.total()
    sim.hands[:] = E[4]
    sim.hands[0] = E[0]
    move = event(sim, (0, 6), int(sign < 0))
    back = event(sim, (0, 6), 1 - move.choice)
    # One launch representative. All work labels leave the same incoming rays.
    start = deepcopy(sim)
    for k in range(3):
        sim = deepcopy(start)
        result, _ = sim.compare(move, Branch((0, 0, k, 4)))
        assert result["outcome"] == "odd" and np.all(sim.reserve2 == 6)
        check(ray(sim.hands[0]), ray(E[4]))
        check(ray(sim.hands[6]), ray(law.pulse(0, -sign * pi / 6)[:, 0]))

    # Before refund, 0 is upper and 6 is triplet. The spectator at 0 rotates
    # on every approved hold and cannot be treated as a new e4 each time.
    r, w = filters(sim, 6)
    step = (ray(r) / (1 - ray(w)))[:3, :3]
    first = np.kron(ray(E[4]), ray(sim.hands[6][:3]) * step)
    pre = np.kron(E, E[:, :3])
    u = law.pulse(0, -sign * pi / 6)
    hold = cp(np.kron(u, u[:3, :3].conj().T))
    tick = np.diag(np.kron(np.ones((5, 5)), step).ravel())
    eta = 13 / 165 * abs(r[4]) ** 2
    advance = tick @ ((1 - 6 * eta) * np.eye(225) + eta * hold)
    every = np.linalg.solve(np.eye(225) - advance, first.ravel()).reshape(15, 15)
    check(eta * np.trace(every), 1 / 5)
    states = {}
    maps = load_maps(sim, back)
    for name, history in (("first_mark", first), ("all_marks", every)):
        joint = history / np.trace(history)
        current = {i: np.zeros((15, 15), complex) for i in (0, 3, 4)}
        for i, k in maps:
            m = PAIR.conj().T @ k @ pre
            if i in current:
                current[i] += m @ joint @ m.conj().T
        check(sum(np.trace(x) for x in current.values()), 1)
        flip = np.kron(np.eye(3), np.diag([1, 1, 1, -1, -1]))
        check(flip @ current[0] @ flip, current[3])
        states[name] = current
    # The current pair after refund is the triplet at 0 and the newly read single at 6.
    ledger = deepcopy(sim)
    assert ledger.apply(back)["outcome"] == "odd"
    assert np.array_equal(ledger.reserve2, start.reserve2) and not ledger.electric.any()
    return ledger, move, states, float(eta)


def census(sim, move):
    """Weights in units of 1/1200. External changes at either watched home are misses."""
    weights = {
        a: 0
        for a in (
            "only0",
            "only6",
            "both",
            "loss0",
            "loss6",
            "hold",
            "move",
            "donation",
            "shared_face",
        )
    }
    for (kind, count, n), prob in zip(
        (("load", 30, 2), ("face", 12, 5), ("reserve", 30, 2)),
        law.OFFER_WEIGHTS,
        strict=True,
    ):
        unit = round(1200 * prob / (count * n))
        check(unit, 1200 * prob / (count * n))
        for index, bit in product(range(count), range(n)):
            op = law.Opportunity(kind, index, bit)
            homes = set(sim.actors(op)) & {0, 6}
            rec = deepcopy(sim).apply(op)
            changed = rec["before"] != rec["after"]
            if not homes:
                assert not changed
            elif len(homes) == 1:
                h = str(next(iter(homes)))
                weights["only" + h] += unit
                if changed:
                    assert rec["outcome"] in ("strict", "transferred")
                    weights["loss" + h] += unit
                else:
                    assert kind != "load" or rec["outcome"] == "insufficient_reserve"
            elif kind == "face":
                assert not changed
                weights["shared_face"] += unit
            elif kind == "reserve":
                assert changed
                weights["donation"] += unit
            else:
                assert changed == (op == move)
                weights["move" if changed else "hold"] += unit
            if len(homes) == 2:
                weights["both"] += unit
    assert list(weights.values()) == [85, 85, 80, 56, 4, 13, 13, 4, 50]
    return weights


def cp(k):
    return np.kron(k, k.conj())


def panel(sign):
    sim, move, groups, eta = refund(sign)
    counts = census(sim, move)
    r, w = filters(sim, 0)
    d = abs(filters(sim, 1)[0][4]) ** 2
    r0, w0 = [cp(np.kron(np.diag(a[:3]), np.eye(5))) for a in (r, w)]
    r6, w6 = [cp(np.kron(np.eye(3), np.diag(a))) for a in (r, w)]
    u = law.pulse(0, -sign * pi / 6)
    hold = cp(np.kron(u[:3, :3].conj().T, u))
    both = r0 @ r6
    b = (85 * w0 + 85 * w6 + (85 - 4 * d) * r6 + 80 * w0 @ (r6 + w6)) / 250
    c = ((85 - 56 * d) * r0 + 80 * r0 @ w6 + 50 * both + 13 * hold @ both) / 250
    loss0, loss6 = 56 * d * r0 / 250, 4 * d * r6 / 250
    joint = both / 250
    effects = np.zeros((5, 15, 15), complex)
    for tag, k in load_maps(sim, move):
        m = k @ PAIR
        effects[tag] += m.conj().T @ m
    check(effects.sum(axis=0), np.eye(15))
    # The code arriving at 0 is the old single from 6.
    v = law.STRENGTH
    off = (1 - v) / 3
    attenuation = off + 2 * sqrt(off * (off + v))
    obs = ray(law.basis(0)[:, 0]) - ray(law.basis(0)[:, 3])
    check(
        effects[0] - effects[3], attenuation * np.kron(np.eye(3), u @ obs @ u.conj().T)
    )
    mass = np.eye(15).ravel()
    check(mass @ (b + c + loss0 + loss6 + 17 * joint), mass)
    inputs = np.column_stack(
        [s.ravel() / np.trace(s) for group in groups.values() for s in group.values()]
    )
    all_ages = np.linalg.solve(np.eye(225) - b - c, inputs)
    first = np.linalg.solve(np.eye(225) - b, inputs)
    results = {}
    for j, (group, tag) in enumerate(product(groups, (0, 3, 4))):
        state = groups[group][tag]
        post = all_ages[:, j]
        final = (joint @ post).reshape(15, 15)
        scores = 13 * np.trace(effects @ final, axis1=1, axis2=2).real
        net = scores[0] - scores[3]
        check(scores.sum(), 13 * np.trace(final))
        outcomes = [
            mass @ loss0 @ post,
            mass @ loss6 @ post,
            4 * np.trace(final),
            scores.sum(),
        ]
        check(sum(outcomes), 1)
        results.setdefault(group, {})[str(tag)] = dict(
            tag_probability=float(np.trace(state).real),
            miss=float((outcomes[0] + outcomes[1]).real),
            shared_reserve=float(outcomes[2].real),
            shared_move=float(scores.sum()),
            shared_total=float(17 * np.trace(final).real),
            shared_on_first_0_mark=float(17 * (mass @ joint @ first[:, j]).real),
            new_tag_per_refund=scores.tolist(),
            contrast=float(net),
            contrast_given_move=float(net / scores.sum()),
        )
    return dict(
        sign=sign,
        weights=counts,
        first_mark=summary(results["first_mark"], eta),
        all_marks=summary(results["all_marks"], 1 / 5),
    )


def summary(results, refund_weight):
    a, h, t = (results[str(tag)] for tag in (0, 3, 4))
    check(a["tag_probability"], h["tag_probability"])
    check(a["shared_total"], h["shared_total"])
    check(a["contrast"], -h["contrast"])
    check(t["contrast"], 0)
    assert a["contrast"] > 0.07 and t["shared_total"] - a["shared_total"] > 0.012
    pooled_joint = sum(
        v["tag_probability"] * v["shared_total"] for v in results.values()
    )
    tag_product = (
        a["tag_probability"] * a["contrast"] - h["tag_probability"] * h["contrast"]
    )
    p, q = [np.array(r["new_tag_per_refund"]) * r["tag_probability"] for r in (a, h)]
    match = p[0] + q[3]
    mismatch = p[3] + q[0]
    check(match - mismatch, tag_product)
    check([p[0], p[3]], [q[3], q[0]])
    # The dephased post-refund state is the average of the two equal-weight
    # branches for each of the two labels. The same aperture is retained.
    erased = (p + q) / 2
    check(erased[0], erased[3])
    check(2 * (erased[0] + erased[3]), match + mismatch)
    return dict(
        weight_per_launch=refund_weight,
        refund_tags=results,
        pooled_joint=pooled_joint,
        tag_product=tag_product,
        match=float(match),
        mismatch=float(mismatch),
        informative_per_launch=float(refund_weight * (match + mismatch)),
        agreement=float(match / (match + mismatch)),
        agreement_dephased=0.5,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    panels = [panel(s) for s in (1, -1)]
    pooled = {}
    for name in ("first_mark", "all_marks"):
        rows = [p[name] for p in panels]
        mass = sum(r["informative_per_launch"] for r in rows)
        pooled[name] = dict(
            informative_per_launch=mass / 2,
            agreement=sum(r["informative_per_launch"] * r["agreement"] for r in rows)
            / mass,
        )
    return dict(panels=panels, equal_signs=pooled)


def verify():
    report = collect()
    assert same(report, json.loads(OUT.read_text()))
    return report


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
