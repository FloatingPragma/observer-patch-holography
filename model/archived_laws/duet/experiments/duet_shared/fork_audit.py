"""Native run audit with independent hand updates and shared integer ledger."""

from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache, partial
from math import exp, pi, sqrt
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as duet

from . import flight, fork_bounds, fork_clock, fork_trial


@lru_cache(maxsize=32)
def instrument(n):
    energy = np.array([0.0, 1.0, 1.0, (3 + sqrt(5)) / 2, (3 + sqrt(5)) / 2])
    u = (3 + n / 2 - energy) / 16
    return np.exp(-u), np.exp((-0.5 + 1j) * u), np.sqrt(1 - np.exp(-u))


def unit(v):
    return v / np.linalg.norm(v)


def sample(weights, rng):
    return int(
        np.searchsorted(np.cumsum(weights), rng.random() * sum(weights), side="right")
    )


@lru_cache(maxsize=128)
def turn(port, choice):
    return duet.pulse(port, (2 * choice - 1) * pi / 6)


def apply_load(model, event, row, hands, rng):
    a, b = model.actors(event)
    t = turn(int(model.mesh.port[event.index]), event.choice)
    first, second = row["before"], row["after"]
    # Hold the two-site ray as a matrix through both measurements.
    pair = np.outer(hands[a], hands[b])
    if row["outcome"] == "strict":
        pair[3:, 3:] *= -1
    pair = t @ pair @ t.conj()
    if first["load"] == second["load"]:
        hands[a] = unit(t @ hands[a])
        hands[b] = unit(t.conj().T @ hands[b])
        return []
    phase = np.exp(1j * first["electric"][0] * np.array([2, 2, 2, -3, -3]) / 18)
    pair = phase.conj()[:, None] * pair.T * phase[None, :]
    active = [(i, h) for i, h in enumerate((a, b)) if second["load"][i] == 1]
    out = []
    for i, h in active:
        groups = np.array([0, 1, 1, 3, 3])
        marginal = (np.abs(pair) ** 2).sum(axis=1 - i)
        effects = [2 / 15 + 0.6 * (groups == g) for g in (0, 1, 3)]
        index = sample([marginal @ e for e in effects], rng)
        filt = np.sqrt(effects[index])
        pair = unit(pair * (filt[:, None] if i == 0 else filt[None, :]))
        out.append(["work", h, (0, 1, 3)[index], None])
    for i, h in active:
        basis = duet.basis(h)
        transformed = basis.conj().T @ (pair if i == 0 else pair.T)
        k = sample((np.abs(transformed) ** 2).sum(axis=1), rng)
        hands[h] = basis[:, k]
        hands[b if i == 0 else a] = unit(transformed[k, :])
        pair = np.outer(hands[a], hands[b])
        out.append(["phase", h, k, None])
    return out


def check_event(model, hands, rng, shared, op, row):
    kind, index, choice, homes, before, after, bits, action = row
    assert (kind, index, choice) == (op.kind, op.index, op.choice)
    assert tuple(homes) == model.actors(op)
    old = model.snapshot(op)
    assert before == [old[k] for k in ("load", "reserve2", "electric")]
    draw = rng.random() if shared else None
    answers = []
    allowed = True
    for h in homes:
        extra = int(model.reserve2[h]) - 6
        yes = bool(draw < exp(-extra / 32)) if shared else None
        rates, tick, wait = instrument(0 if shared else extra)
        v = hands[h]
        ready = rng.random() < (abs(v) ** 2 @ rates) and yes is not False
        if yes is not False:
            hands[h] = unit(v * (tick if ready else wait))
        allowed = allowed and ready
        answers.append(["readiness", h, "ready" if ready else "wait", yes])
    if allowed:
        rec = model.apply(op)
        assert action == rec["outcome"]
        if kind == "load" and action != "insufficient_reserve":
            answers += apply_load(model, op, rec, hands, rng)
    else:
        assert action == "waiting"
    new = model.snapshot(op)
    assert after == [new[k] for k in ("load", "reserve2", "electric")]
    assert answers == bits, (op, answers, bits)
    return old, new


def check(info, rows):
    route = tuple(info["route"])
    assert route == fork_trial.routes()[info["code"]]
    a, b, c = route
    loads = [1] * 20
    loads[a], loads[c], loads[0] = (
        1 + info["source"],
        1 - info["source"],
        1 + info["sign"],
    )
    model = duet.LocalRepair(loads, *flight.layout())
    model.reserve2.fill(6)
    model.reserve2[[a, b]] = 7
    model.energy2 = model.total()
    hands = [duet.OPENING.copy() for h in range(20)]
    seed = info["seed"]
    shared = info["law"] == "duet_shared"
    rng = np.random.default_rng([seed, 0])
    plan = iter(fork_trial.booking(route, info["sign"], info["source"]))
    booked = next(plan)
    for n, row in enumerate(rows):
        if n < info["booked"]:
            op = booked
        else:
            if n == info["booked"]:
                assert booked is None and np.all(model.reserve2 == 6)
                rng = np.random.default_rng([seed, 1])
            u = rng.random()
            q = "load" if u < 0.65 else ("face" if u < 0.9 else "reserve")
            op = duet.Opportunity(
                q,
                int(rng.integers(12 if q == "face" else 30)),
                int(rng.integers(5 if q == "face" else 2)),
            )
        old, new = check_event(model, hands, rng, shared, op, row)
        action = row[-1]
        if n < info["booked"] and action != "waiting":
            booked = next(plan, None)
        stopped = n >= info["booked"] and (
            new["load"] != old["load"] or action == "released"
        )
        assert stopped == (n == len(rows) - 1)
    return len(rows)


def replay(folder, info):
    return check(info, fork_clock.packet(folder, info))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    root = Path(sys.argv[1])
    with ProcessPoolExecutor(max_workers=4) as pool:
        counts = list(
            pool.map(
                partial(replay, root / "native"), fork_bounds.cases(root), chunksize=12
            )
        )
    print(len(counts), "native releases,", sum(counts), "comparisons")
