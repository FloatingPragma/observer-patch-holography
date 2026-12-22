"""Conditional free releases through two visits, independent of a recurrence fit."""

from copy import deepcopy
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.calorimeter.flight import apparatus
from model.candidate_laws.duet.quantum.instrument import Branch, WORK, event
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
SEED = 202612220157
N = 65536
PAIR = (0, 6)
QUIET, HOLD, MISS, MOVE, DEBIT, CREDIT = range(-3, 3)
COLUMNS = ["sign", "n", "refundTag", "m", "cause", "departureTag", "nextReady", "count"]


def launch(s):
    graph = apparatus()[0]
    loads = np.ones(20, int)
    loads[0] += s
    loads[[1, 4, 15, 16]] -= s
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2[:] = 6
    sim.reserve2[list(PAIR)] = 7
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = np.eye(5)[0]
    # Condition only on the first joint approval at either site being
    # this launch with tag 4. Each work label yields the same rays.
    states = []
    for w in range(3):
        active = deepcopy(sim)
        rec, _ = active.compare(event(sim, PAIR, int(s < 0)), Branch((0, 0, w, 4)))
        assert rec["outcome"] == "odd" and np.all(active.reserve2 == 6)
        states.append(active.hands[list(PAIR)])
    assert np.allclose(abs(np.sum(states * states[-1].conj(), axis=-1)), 1)
    return active


def lottery(sim, first):
    """Thin only offers disjoint from both clocks. Classify by native updates."""
    rates = [sim.readiness_amplitudes(sim.store_levels(i)) for i in range(20)]
    settings, weights, codes, peers, slots = [], [], [], [], []
    post = {}
    for (kind, size, bits), p in zip(
        (("load", 30, 2), ("face", 12, 5), ("reserve", 30, 2)),
        law.OFFER_WEIGHTS,
        strict=True,
    ):
        for i, bit in product(range(size), range(bits)):
            op = law.Opportunity(kind, i, bit)
            actors = sim.actors(op)
            after = deepcopy(sim)
            rec = after.apply(op)
            change = rec["before"] != rec["after"]
            if not set(PAIR).intersection(actors):
                assert not change
                continue
            code = QUIET
            if actors == PAIR and rec["outcome"] == "odd":
                code = MOVE if change else HOLD
                if not change:
                    u = law.pulse(int(sim.mesh.port[i]), (2 * bit - 1) * np.pi / 6)
            elif actors == PAIR and change:
                assert not first and kind == "reserve"
                code = DEBIT + bit
            elif change:
                if first:
                    assert actors[0] == 6 and rec["outcome"] == "strict"
                    code = actors[1]
                else:
                    code = MISS
            else:
                assert rec["outcome"] not in ("odd", "quiet", "strict")
            settings.append(op)
            codes.append(code)
            weights.append(p / (size * bits))
            peers.append([rates[i][0][4] for i in actors] + [1] * (5 - len(actors)))
            slots.append([actors.index(i) if i in actors else -1 for i in PAIR])
            if MOVE <= code <= CREDIT:
                post[code] = after
    assert set(codes) == (
        {QUIET, HOLD, MOVE, 15, 16} if first else set(range(QUIET, CREDIT + 1))
    )
    cdf = np.cumsum(weights)
    return (
        settings,
        cdf / cdf[-1],
        np.array(codes),
        np.array(peers),
        np.array(slots).T,
        [rates[k] for k in PAIR],
        u,
        post,
    )


def turn(hands, rows, u):
    hands[0, rows] = hands[0, rows] @ u.T
    hands[1, rows] = hands[1, rows] @ u.conj()


def move(hands, rows, first, u, rng):
    """The moving setting uses the opposite turn. Exchange the two outputs."""
    turn(hands, rows, u.conj().T)
    hands[:, rows] = hands[::-1, rows]
    # On refund the incoming link is scalar on each occupied block.
    # On the next outward move the incoming link is zero.
    single = int(first)
    v = hands[single, rows]
    work = np.stack([np.diag(a).real for a in WORK])
    pw = abs(v) ** 2 @ (work**2).T
    w = (rng.random((len(rows), 1)) > np.cumsum(pw, axis=1)).sum(axis=1)
    b = law.basis(PAIR[single])
    pt = abs((v * work[w]) @ b.conj()) ** 2 / pw[np.arange(len(w)), w, None]
    tag = (rng.random((len(rows), 1)) > np.cumsum(pt, axis=1)).sum(axis=1)
    hands[single, rows] = b.T[tag]
    return w, tag, pw, pt


def audit(sim, op, before, after, yes, pr, code, checked, read, follow):
    """Replay stratified event samples through the full native instrument."""
    actors = sim.actors(op)
    draw = list(map(int, ~yes[: len(actors)]))
    trial = deepcopy(sim)
    trial.hands[list(PAIR)] = before
    if code == MOVE:
        w, tag, pw, pt = read
        draw.extend([w, tag])
    rec, answers = trial.compare(op, Branch(draw))
    assert (rec["before"] != rec["after"]) == (code >= MISS)
    np.testing.assert_allclose(
        [a["probabilities"][0] for a in answers[: len(actors)]],
        pr[: len(actors)],
        atol=1e-12,
        rtol=0,
    )
    if code == MOVE:
        for a, v in zip(answers[2:], (pw, pt), strict=True):
            np.testing.assert_allclose(a["probabilities"], v, atol=1e-12, rtol=0)
    if code <= HOLD or MOVE <= code <= CREDIT:
        overlap = np.sum(after.conj() * trial.hands[list(PAIR)], axis=1)
        np.testing.assert_allclose(abs(overlap), 1, atol=1e-12, rtol=0)
    if follow is not None:
        _, a = trial.compare(event(trial, PAIR, 0, "reserve"), Branch((1, 1)))
        assert abs(a[int(code == MOVE)]["probabilities"][0] - follow) < 1e-12
    checked.add((op.kind, op.index, op.choice, rec["outcome"], tuple(draw)))


def visit(sim, hands, entries, out, first, rng, checked, clocks=None, first6=None):
    settings, cdf, codes, peers, slots, rates, u, post = lottery(sim, first)
    age = np.zeros(len(out), int)
    sampled = set()
    while len(entries):
        k = np.searchsorted(cdf, rng.random(len(entries)))
        pr = peers[k]
        before = hands[:, entries].copy()
        for axis, (prices, _) in enumerate(rates):
            present = np.flatnonzero(slots[axis, k] >= 0)
            pr[present, slots[axis, k[present]]] = (
                abs(before[axis, present]) ** 2 @ prices
            )
        yes = rng.random(pr.shape) < pr
        for axis, (_, filt) in enumerate(rates):
            present = np.flatnonzero(slots[axis, k] >= 0)
            ready = yes[present, slots[axis, k[present]]]
            rows = entries[present]
            if clocks is not None:
                clocks[rows, axis] += 1
                clocks[rows, axis + 2] += ready
            v = hands[axis, rows] * np.array(filt)[(~ready).astype(int)]
            hands[axis, rows] = v / np.linalg.norm(v, axis=1)[:, None]
            if axis == int(first):
                age[rows] += ready
        action = np.where(yes.all(axis=1), codes[k], QUIET)
        if first6 is not None:
            assert first and clocks is not None
            # At 6's first question, retain a ready answer on a contact
            # excluding 0. Read the outcome before any selection on return.
            eligible = (
                (slots[1, k] >= 0) & (slots[0, k] < 0)
                & (clocks[entries, 1] == 1) & (clocks[entries, 3] == 1)
            )
            assert np.all(first6[entries[eligible]] == -1)
            assert set(action[eligible]) <= {QUIET, 15, 16}
            first6[entries[eligible]] = action[eligible] == QUIET
        turn(hands, entries[action == HOLD], u)
        moved = entries[action == MOVE]
        reads = move(hands, moved, first, u, rng)
        out[moved, 2 if first else 5] = reads[1]
        stop = action >= MISS
        all_stops = entries[stop]
        out[all_stops, 4] = action[stop]
        keep = entries[action >= MOVE]
        out[keep, 1 if first else 3] = age[keep]
        assert np.all(age[keep] > 0)
        follow = np.full(len(entries), np.nan)
        if not first:
            for cause, state in post.items():
                home = 6 if cause == MOVE else 0
                rates_after, _ = state.readiness_amplitudes(state.store_levels(home))
                group = entries[action == cause]
                probability = abs(hands[int(home == 6), group]) ** 2 @ rates_after
                out[group, 6] = rng.random(len(group)) < probability
                follow[action == cause] = probability
        # Guarantee coverage of rare mixed refund tags on every
        # recorded exit class. Audit both refusals and approvals.
        strata = 100 * action + 10 * out[entries, 2] + out[entries, 5]
        for a in np.unique(2 * strata + yes.all(axis=1), return_index=True)[1]:
            code = action[a]
            row = entries[a]
            key = (code, out[row, 2], out[row, 5], bool(yes[a].all()))
            if key not in sampled:
                sampled.add(key)
                move_row = int(np.searchsorted(moved, row))
                audit(
                    sim,
                    settings[k[a]],
                    before[:, a],
                    hands[:, row],
                    yes[a],
                    pr[a],
                    code,
                    checked,
                    [v[move_row] for v in reads] if code == MOVE else None,
                    None if np.isnan(follow[a]) else follow[a],
                )
        entries = entries[~stop]
    return post[MOVE]


def panel(s, seed=SEED, clocks=None, first6=None):
    rng = np.random.default_rng([seed, int(s < 0)])
    sim = launch(s)
    out = np.full((N, 7), -1, int)
    out[:, 0] = s
    hands = np.repeat(sim.hands[list(PAIR), None, :], N, axis=1)
    checks = [set(), set()]
    refund = visit(sim, hands, np.arange(N), out, True, rng, checks[0], clocks, first6)
    again = np.flatnonzero(out[:, 4] == MOVE)
    if clocks is not None:
        assert np.array_equal(clocks[:, 3], out[:, 1])
        clocks[:, 4] = out[:, 4] == MOVE
    visit(refund, hands, again, out, False, rng, checks[1])
    assert set(out[:, 4]) == {MISS, MOVE, DEBIT, CREDIT, 15, 16}
    assert set(out[again, 2]) == {0, 3, 4}
    shared = (out[:, 4] >= MOVE) & (out[:, 4] <= CREDIT)
    assert np.array_equal(shared, out[:, 3] > 0)
    assert np.array_equal(shared, out[:, 6] >= 0)
    assert np.array_equal(out[:, 4] == MOVE, out[:, 5] >= 0)
    rows, counts = np.unique(out, axis=0, return_counts=True)
    return np.column_stack([rows, counts]).tolist(), [len(c) for c in checks]


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    plus, a = panel(1)
    minus, b = panel(-1)
    return dict(
        seed=SEED, per_sign=N, audit_settings=[a, b], columns=COLUMNS, rows=plus + minus
    )


def verify():
    result = collect()
    assert same(result, json.loads(OUT.read_text()))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), separators=(",", ":")) + "\n")
    elif sys.argv[1:]:
        raise SystemExit("Use --write to refresh, or no arguments to verify.")
    else:
        print(verify()["audit_settings"])
