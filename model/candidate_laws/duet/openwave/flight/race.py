"""Freely competing payments on the 2–3 opening. Only site 3 needs a quantum effect."""

from collections import Counter
from itertools import combinations_with_replacement
from math import exp
from pathlib import Path
import json
import sys
import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.face_signal.rates import settings
from model.candidate_laws.duet.openwave.flight.read import meter, turn, GRAPH

from . import certificate, local
from ...receipts import same

OUT = Path(__file__).with_suffix(".json")
SLOTS = Counter(settings())
IDENTITY = np.r_[np.eye(3).ravel(), 1.0]
ONE = np.eye(10)
SITES = [0, 7]


def conjugate(u):
    """Pull back a lower 3x3 effect and an upper scalar under u."""
    assert np.max(abs(u[:3, 3:])) < 1e-13
    assert np.max(abs(u[3:, :3])) < 1e-13
    np.testing.assert_allclose(
        u[3:, 3:].conj().T @ u[3:, 3:], np.eye(2), atol=1e-13, rtol=0
    )
    out = np.eye(10, dtype=complex)
    out[:9, :9] = np.kron(u[:3, :3].conj().T, u[:3, :3].T)
    return out


def pullback(amp):
    x = amp[:, :3]
    return np.column_stack(
        ((x.conj()[:, :, None] * x[:, None, :]).reshape(-1, 9), abs(amp[:, 3]) ** 2)
    )


def branch(points, reader, control=False):
    """Form (local part, jumps, reward) of 1200 times the stopped equation."""
    index = {p: i for i, p in enumerate(points)}
    stock = np.array([np.bincount(p, minlength=20) for p in points])
    probability = np.exp(law.BETA * (law.GAMMA - (6 + stock) / 2))
    yes, no = [
        pullback(np.stack([meter(int(b), r) for b in stock[:, 3] + 6]))
        for r in (True, False)
    ]
    n = len(stock)
    local = np.zeros((n, 10, 10), complex)
    reward = np.zeros((n, 10), complex)
    jumps = []
    diag = np.arange(10)
    # Initially sum every measurement without acting, then replace the
    # joint-ready branch by its action. Site 4 is an upper spectator.
    for op, w in SLOTS.items():
        actors = GRAPH.actors(op)
        touch = 3 in actors
        other = [a for a in actors if a != 3]
        y = yes if touch else np.ones_like(yes)
        quiet = yes + no if touch else y
        if 4 in actors and reader == "first":
            retain = 0.0
        elif 4 in actors and reader == "tick":
            retain = 1 - probability[:, 4:5]
        else:
            retain = 1.0
        local[:, diag, diag] += w * (1 - retain * quiet)
        if op.kind == "face" and op.index not in SITES:
            continue
        if op.kind == "load" and (not touch or control):
            continue
        approval = w * np.prod(probability[:, other], axis=1)[:, None] * y
        if op.kind == "face":
            if (
                reader == "winner"
                and op.index == 7
                or reader != "winner"
                and op.index == 0
                and actors[op.choice] == 4
            ):
                reward += approval * IDENTITY
        if 4 in actors and reader != "winner":
            continue
        if op.kind == "load":
            sign = (2 * op.choice - 1) * (1 - 2 * actors.index(3))
            u = turn(int(GRAPH.mesh.port[op.index]), sign)
            local += approval[:, :, None] * (ONE - conjugate(u))
        elif op.kind == "reserve":
            a, b = actors[op.choice], actors[1 - op.choice]
            rows = np.flatnonzero(stock[:, a])
            dest = []
            for i in rows:
                q = list(points[i])
                q.remove(a)
                dest.append(index[tuple(sorted(q + [b]))])
            local[rows[:, None], diag, diag] += approval[rows]
            jumps.append((rows, np.array(dest), approval[rows]))
        else:
            local[:, diag, diag] += approval
    return local, tuple(np.concatenate(q) for q in zip(*jumps, strict=True)), reward


def radius(v):
    """Largest absolute expectation over all site 3 rays."""
    h = v[:, :9].reshape(-1, 3, 3)
    assert np.max(abs(h - h.conj().transpose(0, 2, 1))) < 1e-12
    return max(np.abs(np.linalg.eigvalsh(h)).max(), np.abs(v[:, 9]).max())


def solve(m, reader, control=False):
    points = list(combinations_with_replacement(range(20), m))
    a, (src, dst, jump), b = branch(points, reader, control)
    inv = np.linalg.inv(a)
    v = np.zeros_like(b)
    # Iterate only on actual transfers, summing all local comparisons.
    for iteration in range(160):
        rhs = b.copy()
        np.add.at(rhs, src, jump * v[dst])
        error = rhs - np.einsum("nij,nj->ni", a, v)
        if np.max(abs(error)) < 8e-14:
            break
        v = np.einsum("nij,nj->ni", inv, rhs)
    else:
        raise ArithmeticError("did not converge")
    delta = 50 * exp(law.BETA * (4 * law.GAMMA - 15 - m / 2))
    assert radius(error) / delta < 2e-14
    return points, v


def reflection():
    """Permutation of the price process with the two shared sites fixed."""
    mirror = [18, 9, 2, 3, 8, 19, 13, 17, 4, 1, 10, 11, 16, 6, 15, 14, 12, 7, 0, 5]
    assert all(mirror[j] == i for i, j in enumerate(mirror))
    for groups in (GRAPH.mesh.pair, GRAPH.face_homes):
        assert {frozenset(mirror[h] for h in g) for g in groups} == set(
            map(frozenset, groups)
        )
    assert sorted(mirror[h] for h in GRAPH.face_homes[0]) == list(GRAPH.face_homes[7])
    return mirror


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    bounds = local.collect()
    raw = {}
    for reader, control in (
        ("winner", False),
        ("winner", True),
        ("first", False),
        ("tick", False),
    ):
        table = {}
        for m in (2, 3):
            points, v = solve(m, reader, control)
            assert len(points) == (210 if m == 2 else 1540)
            table.update(certificate.check(points, v, reader, control))
        raw["without_turns" if control else reader] = table
    for reader, key in (("first", "bounds"), ("tick", "ticks")):
        for label, pair in bounds[key].items():
            for sector, (lo, hi) in pair.items():
                assert lo + 2e-13 < raw[reader][label][sector] < hi - 2e-13
    # Verify the symmetry when turning off the three quiet rotations,
    # then test it again on the native lottery.
    for name in ("winner", "without_turns"):
        p = raw[name]
        assert abs(p["None"]["upper"] - 0.5) < 2e-13
        assert abs(p["4"]["upper"] + p["8"]["upper"] - 1) < 4e-13
    assert abs(raw["without_turns"]["None"]["tag03"] - 0.5) < 2e-13
    assert (
        abs(raw["without_turns"]["4"]["tag03"] + raw["without_turns"]["8"]["tag03"] - 1)
        < 4e-13
    )
    p = raw["winner"]
    assert 2.57e-10 < p["None"]["tag03"] - 0.5 < 2.60e-10
    assert p["4"]["upper"] - p["4"]["tag03"] > 2.2e-5
    assert p["8"]["upper"] - p["8"]["tag03"] < -2.2e-5
    return dict(mirror=reflection(), bounds=bounds, probabilities=raw)


def verify():
    result = collect()
    stored = json.loads(OUT.read_text())
    if not same(result, stored):
        raise ValueError("Race changed")
    for reader, rows in result["probabilities"].items():
        for location, channels in rows.items():
            for key, val in channels.items():
                assert abs(stored["probabilities"][reader][location][key] - val) < 1e-13
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
