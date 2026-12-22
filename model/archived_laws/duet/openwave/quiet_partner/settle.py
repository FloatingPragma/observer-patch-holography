"""Integer support, free settlement and record delivery for both quiet-turn openings."""

from collections import Counter, deque
from copy import deepcopy
from fractions import Fraction
from itertools import product
from math import pi
from pathlib import Path
import json

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.calorimeter.flight import apparatus
from model.candidate_laws.duet.quantum.instrument import Branch, event, pair_branches
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
E = np.eye(5, dtype=complex)
SETTINGS = [
    (law.Opportunity(kind, i, bit), Fraction(str(p)) / (count * choices))
    for (kind, count, choices), p in zip(
        (("load", 30, 2), ("face", 12, 5), ("reserve", 30, 2)),
        law.OFFER_WEIGHTS,
        strict=True,
    )
    for i, bit in product(range(count), range(choices))
]
assert len(SETTINGS) == 180 and sum(p for _, p in SETTINGS) == 1


def key(sim):
    return sim.load.tobytes(), sim.reserve2.tobytes(), sim.electric.tobytes()


def unpack(k):
    return tuple(np.frombuffer(s, dtype=int) for s in k)


def opening(sign, source, other=None):
    graph, adj, diameter = apparatus()
    loads = np.ones(20, int)
    loads[0] += sign
    loads[[1, 4, 15, source]] -= sign
    if other is not None:
        assert other in (5, 13)
        loads[other] -= sign
    sim = law.ExponentialRepair(loads, *graph)
    assert source in (10, 12)
    sim.reserve2[:] = 6
    sim.reserve2[[0, 6]] = 7
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = np.eye(5)[0]
    sim.check()
    sim.budget_check()
    return sim, adj, diameter


def support(sim, sign, source, other=None):
    """Identify every active setting before launch and before 6's first exit."""
    r = [
        sim.readiness_amplitudes(sim.store_levels(h))[0][0 if h == 0 else 4]
        for h in range(20)
    ]
    moving = event(sim, (0, 6), int(sign < 0))
    approved = 0.0
    quiet = []
    for op, p in SETTINGS:
        actors = sim.actors(op)
        if {0, 6}.intersection(actors):
            approved += float(p) * np.prod([r[h] for h in actors])
        else:
            trial = deepcopy(sim)
            rec = trial.apply(op)
            assert key(trial) == key(sim)
            if op.kind == "load" and 15 in actors and rec["outcome"] == "quiet":
                assert actors in ((5, 15), (10, 15)) and p == Fraction(13, 1200)
                quiet.append(op)
    active = [j for j in (5, 10) if j in (source, other)]
    assert Counter(sim.actors(op)[0] for op in quiet) == {j: 2 for j in active}
    launch = 0.0
    u = law.pulse(0, -sign * pi / 6)
    for work in range(3):
        cur = deepcopy(sim)
        labels = (0, 0, work, 4)
        rec, replies = cur.compare(moving, Branch(labels))
        launch += np.prod(
            [r0["probabilities"][j] for r0, j in zip(replies, labels, strict=True)]
        )
        assert rec["outcome"] == "odd" and rec["port"] == 0 and replies[-1]["home"] == 0
        assert (
            abs(cur.hands[0, 4]) > 1 - 1e-12
            and abs(np.vdot(u[:, 0], cur.hands[6])) > 1 - 1e-12
        )
        assert (cur.reserve2 == 6).all() and cur.load[6] == 1 + sign
    launch *= float(next(p for op, p in SETTINGS if op == moving)) / approved
    exits = Counter()
    touched = Fraction(0)
    post = []
    for op, p in SETTINGS:
        actors = cur.actors(op)
        if 6 in actors:
            touched += p
        trial = deepcopy(cur)
        rec = trial.apply(op)
        if key(cur) != key(trial):
            assert op.kind == "load" and p == Fraction(13, 1200)
            if rec["outcome"] == "strict":
                assert actors == (6, 15)
                assert trial.reserve2[[6, 15]].tolist() == [7, 7]
                exits["strict"] += 1
            else:
                assert (
                    actors == (0, 6)
                    and rec["outcome"] == "odd"
                    and key(trial) == key(sim)
                )
                exits["refund"] += 1
        elif op.kind == "load":
            if actors == (0, 6):
                assert rec["outcome"] == "odd" and op == moving
            elif 0 in actors or 6 in actors:
                assert rec["outcome"] == "insufficient_reserve"
            elif 15 in actors and rec["outcome"] == "quiet":
                post.append(op)
    assert post == quiet and touched == Fraction(165, 1200)
    assert exits == {"strict": 2, "refund": 1}
    return cur, float(approved), float(launch)


def settlement(sign, source, other=None):
    sim, adj, diameter = opening(sign, source, other)
    survivors = np.count_nonzero(sim.initial - 1) - 2
    start = key(sim)
    arrival = key(support(sim, sign, source, other)[0])
    transient = {start}
    queue = deque([start])
    immediate = set()
    terminal = set()
    blank = 0
    while queue:
        state = queue.popleft()
        load, q, e = unpack(state)
        assert np.max(abs(sim.cycles.T @ e)) <= 1
        if not e.any():
            assert np.array_equal(load, sim.initial) and q.sum() == 122
            blank += 1
        else:
            assert e @ e == 1 and (q == 6).all()
        # Every face has five edges, so none can release at this cut.
        for op, _ in SETTINGS:
            if op.kind == "face":
                continue
            sim.load[:], sim.reserve2[:], sim.electric[:] = load, q, e
            row = sim.apply(op)
            # Once 6 loses the launch sign, restoration before a strict
            # cancellation requires this same directed setting.
            if load[6] != 1 + sign and sim.load[6] == 1 + sign:
                assert op == event(sim, (0, 6), int(sign < 0))
                assert row["outcome"] == "odd" and not e.any()
            if row["outcome"] == "strict":
                assert max(abs(sim.cycles.T @ sim.electric)) <= 2
                assert (
                    set(sim.load - 1) == {0, -sign}
                    and np.count_nonzero(sim.load - 1) == survivors
                )
                if key(sim) not in terminal:
                    assert law.sphere._consent(sim.load, np.array(adj).T, diameter) == (
                        1 if sign > 0 else 2
                    )
                immediate.add(state)
                terminal.add(key(sim))
            elif row["before"] != row["after"]:
                if e.any():
                    # No turn except a direct refund can move a sign here.
                    assert row["outcome"] == "odd" and not sim.electric.any()
                else:
                    assert row["outcome"] in ("transferred", "odd")
                after = key(sim)
                if after not in transient:
                    queue.append(after)
                    transient.add(after)

    # Every transient ledger admits a strict repair in one offer.
    assert immediate == transient and arrival in transient
    assert blank == 210

    # All predecessor lists are delivered by previous-version neighbour union.
    journal = [1 << i for i in range(20)]
    for _ in range(diameter):
        assert set(journal) != {(1 << 20) - 1}
        journal = [
            m | journal[i] | journal[j] | journal[k]
            for m, (i, j, k) in zip(journal, adj, strict=True)
        ]
    assert set(journal) == {(1 << 20) - 1}
    return dict(
        blank=blank,
        away=len(transient) - blank,
        can_cancel=len(immediate),
        terminal=len(terminal),
        delivery_rounds=diameter,
    )


def check(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=1e-12)


def ray(v):
    return np.outer(v, v.conj())


def cp(u):
    return np.kron(u, u.conj())


def terminal(sim, op):
    """Pull back the phase AND work reports of 6. The ready filters precede this input."""
    a, b = sim.actors(op)
    ready = np.kron(
        *[sim.readiness_amplitudes(sim.store_levels(h))[1][0] for h in (a, b)]
    )
    # The traveller is always at 6, the other hand is upper.
    lift = np.kron(E[:, :3], E[:, 3:]) if a == 6 else np.kron(E[:, 3:], E[:, :3])
    lift = lift / ready[:, None]
    work = np.zeros((3, 6, 6), complex)
    phase = np.zeros((5, 6, 6), complex)
    maps, rec = pair_branches(sim, op)
    strict = rec["outcome"] == "strict"
    assert (a == 6 and b == 15) if strict else (a == 0 and b == 6)
    for labels, k in maps.items():
        if labels[:2] != (0, 0):
            continue
        m = k @ lift
        effect = m.conj().T @ m
        work[labels[2]] += effect
        phase[labels[-2 if strict else -1]] += effect
    check(phase.sum(axis=0), np.eye(6))
    check(work, np.array([2, 2, 11])[:, None, None] * np.eye(6) / 15)
    check(phase[1:3], 0)
    check(phase[0], phase[3])
    return phase


def probabilities(effects, x):
    y = np.trace(effects @ x, axis1=1, axis2=2)
    check(y.imag, 0)
    check(y.sum(), 1)
    return y.real


def witness(sim, sign, source):
    """6's native phase probabilities on concrete positive offer words.

    Prefixes allow no turn, one approved 10-15 question before launch,
    one after it, or both with cancelling orientations. Work labels are summed.
    """
    moving = event(sim, (0, 6), int(sign < 0))
    result = {}
    for name, pre, post in (
        ("none", False, False),
        ("prior", True, False),
        ("later", False, True),
        ("opposite_pair", True, True),
    ):
        cur = deepcopy(sim)
        for stage in (0, 1):
            if (pre, post)[stage]:
                rec, answers = cur.compare(event(cur, (10, 15), stage), Branch((0, 0)))
                assert rec["outcome"] == (
                    "quiet" if source == 10 else "insufficient_reserve"
                )
                assert len(answers) == 2 and rec["before"] == rec["after"]
                if source == 10:
                    assert rec["port"] == 1
            if stage == 0:
                cur.compare(moving, Branch((0, 0, 2, 4)))
        result[name] = []
        for bit in (0, 1):
            stop = event(cur, (6, 15), bit)
            total = np.zeros(5)
            for w, j in product(range(3), repeat=2):
                rec, a = deepcopy(cur).compare(stop, Branch((0, 0, w, j)))
                assert rec["outcome"] == "strict" and rec["port"] == 5
                assert (
                    a[2]["home"] == a[4]["home"] == 6 and a[4]["analyser"] == "native"
                )
                total += (
                    a[2]["probabilities"][w]
                    * a[3]["probabilities"][j]
                    * np.array(a[4]["probabilities"])
                )
            check(total.sum(), 1)
            result[name].append(float(total[4]))
    check(result["none"], result["opposite_pair"])
    if source == 12:
        check(result["none"], result["prior"])
        check(result["none"], result["later"])
    else:
        assert max(abs(np.subtract(result["none"], result["prior"]))) > 0.01
    return result


def predictions(sim, sign, source):
    """Average all prior turns, every wait and every hold. No sampling."""
    cur, approval, launch = support(sim, sign, source)
    p, (r, w) = cur.readiness_amplitudes(cur.store_levels(6))
    d = p[4]
    rate = 26 * d * d / 1200 if source == 10 else 0.0
    turn = law.pulse(1, pi / 6)[3:, 3:]
    quiet = (cp(turn) + cp(turn.conj().T)) / 2
    initial = ray(E[4, 3:])
    before = np.linalg.solve(
        (approval + rate) * np.eye(4) - rate * quiet, approval * initial.ravel()
    ).reshape(2, 2)
    check(np.trace(before), 1)
    # Until a question of 6 arrives, any number of upper turns may intervene.
    ask = 165 / 1200
    gap = np.linalg.solve((ask + rate) * np.eye(4) - rate * quiet, ask * np.eye(4))
    u = law.pulse(0, -sign * pi / 6)
    triplet = ray(u[:3, 0])
    ready = cp(np.diag(r[:3]))
    wait = cp(np.diag(w[:3]))
    hold = cp(u[:3, :3].conj().T)
    eta = 13 * d / 165
    survive = wait + (1 - 4 * eta) * ready + eta * hold @ ready

    # Coordinates are (traveller density entry, spectator density entry).
    # A fresh gap precedes each 6 question including the terminal one.
    def arriving(rho):
        x = np.kron(triplet.ravel(), rho.ravel())
        y = np.linalg.solve(np.eye(36) - np.kron(survive, gap), x)
        stopped = 3 * eta * np.kron(ready, gap) @ y
        joint = stopped.reshape(3, 3, 2, 2).transpose(0, 2, 1, 3).reshape(6, 6)
        check(np.trace(joint), 1)
        check(joint, joint.conj().T)
        return joint

    strict = [terminal(cur, event(cur, (6, 15), b)) for b in (0, 1)]
    scores = [probabilities(a, arriving(before)) for a in strict]
    check(*scores)
    no_prior = probabilities(strict[0], arriving(initial))
    # Independent contraction identity. Port 1's upper projector axis
    # is transverse to the e4 population axis.
    c = np.cos(pi / 6)
    z = np.diag([-1, 1])
    check((quiet @ z.ravel()).reshape(2, 2), c * z)
    pre = approval / (approval + rate * (1 - c))
    t = ask / (ask + rate * (1 - c))
    moment = (
        3
        * eta
        * t
        * np.trace(
            (ready @ np.linalg.solve(np.eye(9) - t * survive, triplet.ravel())).reshape(
                3, 3
            )
        )
    )
    base = abs(law.pulse(5, pi / 6)[4, 4]) ** 2
    check(scores[0][4], 0.5 + (base - 0.5) * pre * moment)
    # Refused questions on face 4 can reveal the placement too. For
    # censorship from opening onward, exclude all its offers at 6.
    at6 = sim.readiness_amplitudes(sim.store_levels(6))[0][4]
    assert [
        i
        for i, homes in enumerate(sim.face_homes)
        if 6 in homes and set(homes).intersection({10, 12})
    ] == [4]
    censor = approval + 25 / 1200 * (1 - at6 * d**4)
    pre_censored = censor / (censor + rate * (1 - c))
    unseen = survive - 25 / 165 * (ready + wait)

    def mass(z):
        v = ready @ np.linalg.solve(np.eye(9) - z * unseen, triplet.ravel())
        return float(2 * eta * z * np.trace(v.reshape(3, 3)).real)

    no_face = mass(1)
    assert 0 < no_face < 2 / 3
    # On refund the single arriving at 6 comes from 0. Prior approved
    # holds at 0 have probability 1/4 per accepted hold or exit setting.
    back = event(cur, (0, 6), int(sign > 0))
    effects = terminal(cur, back)
    spectator = np.linalg.solve(
        np.eye(4) - cp(u[3:, 3:]) / 4, 0.75 * initial.ravel()
    ).reshape(2, 2)
    # Verify no dependence on the triplet for this terminal marginal.
    for a in effects:
        check(a, np.kron(a[::3, ::3], np.eye(3)))
    refund = probabilities(effects, np.kron(spectator, triplet))
    return dict(
        launch=launch,
        first_approval=float(approval),
        quiet_per_offer=float(rate),
        exit_hazard_per_ready=float(3 * eta),
        strict_per_launch=2 / 3,
        refund_per_launch=1 / 3,
        work_given_exit=[2 / 15, 2 / 15, 11 / 15],
        strict_tag4_population_contrast=dict(
            base=float(2 * base - 1),
            before_launch=float(pre),
            per_question=float(t),
            mean_power=float(moment.real),
        ),
        exclude_face4=dict(
            strict_per_launch=no_face,
            strict_tag4_if_excluding_since_launch=float(
                0.5 + (base - 0.5) * pre * mass(t) / no_face
            ),
            launch_without_prior_face4=float(launch * approval / censor),
            strict_tag4_if_excluding_since_opening=float(
                0.5 + (base - 0.5) * pre_censored * mass(t) / no_face
            ),
        ),
        phase_given_strict=scores[0].tolist(),
        phase_given_refund=refund.tolist(),
        phase_per_launch=((2 * scores[0] + refund) / 3).tolist(),
        strict_4_without_prior=float(no_prior[4]),
        witness_strict_4=witness(sim, sign, source),
    )


def verify_panels():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    panels = []
    for sign in (1, -1):
        a, b = [opening(sign, source)[0] for source in (10, 12)]
        assert np.flatnonzero(a.load != b.load).tolist() == [10, 12]
        assert a.total() == b.total() and a.load.sum() == b.load.sum()
        assert key(a)[1:] == key(b)[1:] and np.array_equal(a.hands, b.hands)
        # Even with identical readiness, face 4 reveals the changed load.
        assert 10 in a.face_homes[4] and 6 in a.face_homes[4]
        for port, bit in product(set(a.mesh.port), (0, 1)):
            u = law.pulse(port, (2 * bit - 1) * pi / 6)
            check(u @ law.DOUBLET, law.DOUBLET @ u)
        for source, sim in ((10, a), (12, b)):
            summary = settlement(sign, source)
            assert summary["away"] == (9 if source == 10 else 11)
            assert summary["terminal"] == (434 if source == 10 else 438)
            panels.append(
                dict(
                    source=source,
                    sign=sign,
                    settlement=summary,
                    **predictions(sim, sign, source),
                )
            )
        x, y = panels[-2:]
        for key0 in (
            "launch",
            "first_approval",
            "exit_hazard_per_ready",
            "phase_given_refund",
        ):
            check(x[key0], y[key0])
        assert y["phase_given_strict"][4] - x["phase_given_strict"][4] > 0.05
    assert panels[0]["settlement"] == panels[2]["settlement"]
    assert panels[1]["settlement"] == panels[3]["settlement"]
    return panels


def verify():
    report = verify_panels()
    assert same(report, json.loads(OUT.read_text()))
    return report


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
