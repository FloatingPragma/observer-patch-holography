"""Decode a signed cut from terminal phase answers on two exterior walks."""

from copy import deepcopy
from fractions import Fraction
from itertools import product
import json
from math import prod
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event
from ..receipts import same
from . import loop, return_calibration
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
WALK = (15, 5, 19, 9, 2, 3, 4, 7, 17, 12, 11, 16, 7, 17, 8, 3, 2, 1, 5, 19, 14, 10, 15)
# Read in reverse except for a source going from 0 to 13.
WRITERS = {
    "blank": (),
    "short": (0, 1, 2, 9, 18, 13),
    "live": (0, 1, 2, 9, 18, 13),
    "placed": (),
    "detour": (0, 1, 5, 19, 14, 13),
    "return": (0, 1, 5, 19, 9, 2, 1, 0),
    "rewrite": (0, 1, 5, 19, 9, 2, 1, 5, 19, 14, 13),
}
PRICE = 30
LIMIT = PRICE - 3 - 12


def certificate(graph):
    mesh, D, C = graph
    c = np.zeros(30, int)
    assert set(WALK).isdisjoint({0, 13, 6}) and WALK[0] == WALK[-1] == 15
    for i, j in zip(WALK, WALK[1:]):
        c[mesh.pair.tolist().index(sorted((i, j)))] += 1 if i < j else -1
    f = np.array([0, 0, 5, 5, 0, 1, 0, 1, 4, 4, 5, 5, 4, 4, 4, 0, 0, 3, 4, 3])
    assert not (D @ c).any() and c @ c == 24
    assert f[13] - f[0] == 4
    assert not ((c + D.T @ f) % 6).any() and not ((C.T @ c) % 6).any()
    assert not (D.T @ f)[c == 0].any()
    rims = []
    for m in range(1, 5):
        inside = (f >= m).astype(int)
        assert inside[13] and not any(inside[[0, 6, 15]])
        crossing = np.flatnonzero(D.T @ inside)
        assert all(c[crossing])
        rims.append(dict(homes=np.flatnonzero(inside).tolist(), edges=crossing.tolist()))
    # A real-valued gradient carries the same dipole and zero circulation.
    u = np.array([0, 2, 3, 3, 2, 3, 2, 3, 4, 4, 4, 4, 5, 7, 5, 3, 3, 4, 5, 4])
    dipole = np.eye(20, dtype=int)[13] - np.eye(20, dtype=int)[0]
    assert np.array_equal(D @ D.T @ u, 6 * dipole) and c @ D.T @ u == 0
    alternate = D.T @ u + C[:, 4]
    assert np.array_equal(D @ alternate, 6 * dipole) and not c @ alternate
    assert not alternate[mesh.pair.tolist().index([6, 15])]
    assert any(alternate[c != 0] % 3)
    return (
        c,
        dipole,
        dict(
            walk=list(WALK), c=c.tolist(), f=f.tolist(), gradient_numerator=u.tolist(), rims=rims
        ),
    )


def proposals(sim, ops):
    """Successive questions share a home. Count all unrelated offers."""
    pending = set()
    p = Fraction(1)
    weights = {
        k: Fraction(str(v)) / 60
        for k, v in zip(("load", "face", "reserve"), law.OFFER_WEIGHTS, strict=True)
    }
    for op in reversed(ops):
        homes = set(sim.actors(op))
        pending.update(homes)
        p *= weights[op.kind] / touch(sim, pending)
    assert all(set(sim.actors(a)) & set(sim.actors(b)) for a, b in zip(ops, ops[1:]))
    return float(p)


def detector(sim, op):
    """Sum both work answers and the other phase. Read the first phase at 6."""
    raw = np.zeros(5)
    for i, j in product(range(3), repeat=2):
        key = (0, 0, i, j)
        row, reads = deepcopy(sim).compare(op, Branch(key))
        assert row["outcome"] == "strict" and reads[4]["home"] == 6
        mass = prod(r["probabilities"][k] for r, k in zip(reads[:4], key, strict=True))
        raw += mass * np.array(reads[4]["probabilities"])
    return float(sum(raw)), raw / sum(raw)


def history(graph, name, sign, probe, orientation, axis, c, dipole, *, mark=None, tick=False):
    path = WRITERS[name] if name == "live" else WRITERS[name][::-1]
    loads = np.ones(20, int)
    loads[15], loads[6] = 1 + probe, 1 - probe
    if name in ("live", "placed"):
        loads[0 if name == "live" else 13] += sign
    elif path:
        loads[path[0]] -= sign
        if path[0] != path[-1]:
            loads[path[-1]] += sign
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2[:] = 2 * PRICE
    sim.hands[:] = np.eye(5)[4]
    if axis is not None:
        sim.hands[15] = law.basis(axis)[:, 3 if axis == -1 else 0]
    sim.energy2 = sim.total()
    sim.check()
    ops = []
    prices = []
    weight = 1.0

    def ask(op, outcome):
        nonlocal weight
        key = (0,) * len(sim.actors(op)) + {"odd": (2, 4), "strict": (2, 2, 4, 4)}.get(
            outcome, ()
        )
        if outcome == "hold":
            outcome, key = "odd", (0, 0)
        if outcome == "waiting":
            key = (1, 1)
        row, reads = sim.compare(op, Branch(key))
        assert row["outcome"] == outcome
        weight *= prod(r["probabilities"][k] for r, k in zip(reads, key, strict=True))
        ops.append(op)
        a, b = row["before"]["reserve2"], row["after"]["reserve2"]
        prices.append((a, b))
        return (sum(a) - sum(b)) // 2

    for i, j in zip(path, path[1:]):
        strict = j == 0 and path[0] == 13
        t = sign if name == "live" else -sign
        ask(loop.move(sim, i, j, t), "strict" if strict else "odd")
    if name in ("live", "placed"):
        for edge in ((13, 14), (14, 19), (5, 19)):
            ask(event(sim, edge, 0), "waiting")
        assert sim.load[13] == 1 + sign
    face = law.Opportunity("face", 5, sim.face_homes[5].index(1))
    ask(face, "released" if name == "rewrite" else "stable")
    assert sim.reserve2[15] == 2 * PRICE
    if tick:
        # 6 waits. Home 15 gets one more ready answer without a turn.
        op = event(sim, (6, 15), 0)
        row, reads = sim.compare(op, Branch((1, 0)))
        assert row["outcome"] == "waiting"
        weight *= reads[0]["probabilities"][1] * reads[1]["probabilities"][0]
        ops.append(op)
    if mark is not None:
        # A round trip or four reserve transfers on the same axial port.
        contact = event(sim, (10, 15), 0)
        before = sim.snapshot(contact)
        assert sim.mesh.port[contact.index] == 1
        if mark:
            move = loop.move(sim, 15, 10, probe).choice
            for choice, new, kind in (
                (1 - move, 15, "hold"), (move, 10, "odd"),
                (move, 10, "hold"), (1 - move, 15, "odd"),
            ):
                ask(event(sim, (10, 15), choice), kind)
                assert sim.load[new] == 1 + probe
        else:
            for choice in (1, 0, 1, 0):
                ask(event(sim, (10, 15), choice, "reserve"), "transferred")
        assert sim.snapshot(contact) == before
        assert abs(sim.hands[10, 4]) > 1 - 1e-12
    # Audit only. The phase decoder gets no load, edge or reserve entries.
    e = sim.electric.copy()
    s = sign if name == "live" or (path and path[0] == 13) else 0
    assert np.array_equal(sim.divergence @ e, s * dipole)
    x = int(-c @ e)
    stop = event(sim, (6, 15), 1)
    trail = WALK[::orientation]
    work = sum(
        ask(loop.move(sim, i, j, probe), "odd") for i, j in zip(trail, trail[1:])
    )
    assert work == 24 + 2 * probe * orientation * x
    assert sim.reserve2[15] == 2 * PRICE - work
    hit, phase = detector(sim, stop)
    ops.append(stop)
    assert [sum(h in sim.actors(op) for op in ops) for h in (6, 15)] == [
        2 + int(tick), 4 + 4 * (mark is not None) + int(tick)
    ]
    chance = proposals(sim, ops)
    assert 0 < weight * hit * chance <= 1
    return (
        phase,
        prices,
        dict(proposal=chance, match=weight * hit * chance, work=work),
        (s, x, int(e[stop.index])),
    )


def panel(graph, name, sign, probe, direction, c, dipole, prices):
    answers = []
    chance = None
    for axis in (0, 1):
        phase, bills, row, audit = history(
            graph, name, sign, probe, direction, axis, c, dipole
        )
        key = (name, sign * probe, direction)
        assert prices.setdefault(key, bills) == bills
        if chance is not None:
            assert abs(row["match"] / chance - 1) < 1e-11
        else:
            chance = row["match"]
        answers.append(phase.tolist())
    row.update(phase_at_6=answers)
    return row, audit


def read(row):
    a, b = row["phase_at_6"]
    return complex(a[0] - a[3], b[3] - b[0])


def coarse(v):
    return np.array([v[0] + v[3], v[1], v[2], v[4]])


def decode(forward, reverse, blanks, theta):
    a, b = read(forward) / read(blanks[0]), read(reverse) / read(blanks[1])
    ratio = a / b
    xs = np.arange(-LIMIT, LIMIT + 1)
    err = abs(np.exp(2j * theta * xs) - ratio)
    x = int(xs[np.argmin(err)])
    assert min(err) < 1e-10
    return x, {0: 0, 4: 1, 2: -1}[x % 6], float(np.angle(ratio))


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    c, dipole, proof = certificate(graph)
    theta = return_calibration.verify()["angle"]
    assert abs(theta - 5 / 18) < 1e-12
    gap = min(abs(np.angle(np.exp(2j * theta * k))) for k in range(1, 2 * LIMIT + 1))
    assert gap > 0.17
    # One error budget for two raw and two blank complex contrasts.
    assert 4 * np.arcsin(np.sqrt(2) * 0.0005 / 0.037) < 0.085
    prices = {}
    rows = []
    for probe in (-1, 1):
        for name in WRITERS:
            for sign in (1,) if name == "blank" else (1, -1):
                arms = []
                for d in (1, -1):
                    row, audit = panel(graph, name, sign, probe, d, c, dipole, prices)
                    arms.append(row)
                if name == "blank":
                    blanks = arms
                    assert min(abs(read(arm)) for arm in blanks) > 0.037
                x, s, angle = decode(*arms, blanks, theta)
                assert (s, x) == audit[:2]
                terminal = audit[2]
                assert (terminal != 0) == (name == "rewrite")
                for arm, blank, d in zip(arms, blanks, (1, -1), strict=True):
                    # The 15 to 6 crossing reads the adjoint link.
                    assert (
                        abs(
                            read(arm) / read(blank)
                            - np.exp(1j * theta * (d * x + terminal))
                        )
                        < 1e-10
                    )
                    for y in arm["phase_at_6"]:
                        np.testing.assert_allclose(
                            coarse(y),
                            coarse(blank["phase_at_6"][0]),
                            atol=1e-12,
                            rtol=0,
                        )
                rows.append(
                    dict(
                        writer=name,
                        orientation=sign,
                        probe=probe,
                        forward=arms[0],
                        reverse=arms[1],
                        angle=angle,
                        decoded_walk=x,
                        decoded_cut=s,
                        terminal_audit=terminal,
                    )
                )
    for row in rows:
        if row["writer"] in ("live", "placed"):
            compare = "short" if row["writer"] == "live" else "blank"
            ref = next(r for r in rows if r["writer"] == compare
                       and r["probe"] == row["probe"]
                       and (compare == "blank" or r["orientation"] == row["orientation"]))
            for side in ("forward", "reverse"):
                np.testing.assert_allclose(row[side]["phase_at_6"], ref[side]["phase_at_6"],
                                           atol=1e-12, rtol=0)
    upper = {}
    for name in WRITERS:
        y, bills, _, _ = history(graph, name, 1, -1, 1, None, c, dipole)
        assert prices[name, -1, 1] == bills
        assert abs(y[0] - y[3]) < 1e-12
        upper[name] = y.tolist()
        np.testing.assert_allclose(y, upper["blank"], atol=1e-12, rtol=0)
    return dict(
        certificate=proof,
        theta=theta,
        limit=LIMIT,
        min_phase_gap=float(gap),
        rows=rows,
        upper_control=upper,
    )


def verify():
    result = collect()
    saved = json.loads(RECEIPT.read_text())
    if not same(result, saved):
        raise ValueError("Exterior phase decoder changed")
    for a, b in zip(result["rows"], saved["rows"], strict=True):
        for d in ("forward", "reverse"):
            for key in ("match", "proposal"):
                assert abs(a[d][key] / b[d][key] - 1) < 1e-10
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
