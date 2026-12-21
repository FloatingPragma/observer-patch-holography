"""A signed trail leaves a phase reading on a separate pair's first detector."""

from copy import deepcopy
from fractions import Fraction
from functools import cache
import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.calorimeter.flight import apparatus
from model.candidate_laws.duet.openwave.release import touch
from model.candidate_laws.duet.quantum.instrument import Branch, event, pair_branches
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
TRAIL = (0, 1, 2, 9, 18, 13, 12, 11, 10)
FACES = (3, 8, 1, 9, 5)
E4 = np.eye(5)[4]
CHECK = (6, 15)
STOP = (6, 16)


def start(sign, k, probe_sign):
    loads = np.ones(20, int)
    loads[[0, 10, 15, 16]] = [1 + sign, 1 - sign, 1 + probe_sign, 1 - probe_sign]
    sim = law.ExponentialRepair(loads, *apparatus()[0])
    sim.reserve2[:] = 6
    sim.reserve2[0] = 13
    sim.reserve2[list(TRAIL[1:-1])] = 7
    sim.reserve2[list(CHECK)] = 9
    sim.energy2 = sim.total()
    sim.hands[:] = E4
    if k is not None:
        sim.hands[15] = law.OPENING
        sim.hands[15, 3:] *= 1j**k
    sim.check()
    sim.budget_check()
    return sim


@cache
def lottery(word):
    """Exact proposal factor for successive marks on the participating journals."""
    sim = start(1, None, 1)
    # Any edge read or updated has both endpoints in the local actor set.
    for f, edges in enumerate(sim.face_edges):
        assert set(sim.mesh.pair[edges].flat) <= set(sim.face_homes[f])
    rates = dict(
        zip(
            ("load", "face", "reserve"),
            map(lambda x: Fraction(str(x)), law.OFFER_WEIGHTS),
            strict=True,
        )
    )
    future = set()
    previous = set()
    weight = Fraction(1)
    for op in reversed(word):
        homes = set(sim.actors(op))
        assert not previous or homes & previous
        previous = homes
        future |= homes
        # 30 pairs times two settings or twelve faces times five payees.
        weight *= rates[op.kind] / 60 / touch(sim, future)
    return float(weight)


def complete(sim):
    """Exhibit a positive continuation from the terminal detector."""
    assert np.all(sim.load == 1)
    while np.max(abs(sim.cycles.T @ sim.electric)) > 2:
        face = int(np.argmax(abs(sim.cycles.T @ sim.electric)))
        rec, _ = sim.compare(law.Opportunity("face", face, 0), Branch((0,) * 5))
        assert rec["outcome"] == "released"
    _, adj, bound = apparatus()
    assert law.sphere._consent(sim.load, np.array(adj).T, bound) == 0
    sim.check()


def terminal(sim, op, probe_sign):
    """Marginalize all work and partner tags at the first question of 16."""
    assert sim.snapshot(op) == dict(
        load=[1 + probe_sign, 1 - probe_sign], reserve2=[6, 6], electric=[0]
    )
    assert not np.any(sim.electric[sim.divergence[16] != 0])
    branches, rec = pair_branches(sim, op)
    assert rec["outcome"] == "strict"
    psi = np.kron(sim.hands[6], sim.hands[16])
    full = np.zeros((3, 3, 5, 5))
    for key, matrix in branches.items():
        if key[:2] == (0, 0):
            full[key[2:]] = np.linalg.norm(matrix @ psi) ** 2
    ready = float(full.sum())
    full /= ready
    tags = full.sum(axis=(0, 1, 2))
    # Execute the native detector independently. With a pure upper partner,
    # the strict sign acts as a local block phase and outputs factor.
    direct = np.zeros(5)
    for w in range(3):
        end = deepcopy(sim)
        rec, logs = end.compare(op, Branch((0, 0, 2, w)))
        assert rec["outcome"] == "strict" and logs[5]["home"] == 16
        assert (
            abs(ready - logs[0]["probabilities"][0] * logs[1]["probabilities"][0])
            < 2e-12
        )
        direct += logs[3]["probabilities"][w] * np.array(logs[5]["probabilities"])
    np.testing.assert_allclose(direct, tags, atol=2e-12, rtol=0)
    complete(end)
    # Keep even the joint work and partner tags, merging only tags 0 and 3 at 16.
    full[..., 0] += full[..., 3]
    return tags, ready, full[..., [0, 1, 2, 4]]


def path(sign, block, k, probe_sign=1):
    sim = start(sign, k, probe_sign)
    word = []
    bills = []
    probability = 1.0

    def take(op, answers):
        nonlocal probability
        assert 16 not in sim.actors(op)
        word.append(op)
        rec, logs = sim.compare(op, Branch(answers))
        bills.append((rec["before"]["reserve2"], rec["after"]["reserve2"]))
        for log, i in zip(logs, answers, strict=True):
            probability *= log["probabilities"][i]
        return rec

    for a, b in zip(TRAIL[:-1], TRAIL[1:], strict=True):
        strict = b == 10
        bit = 0 if strict else int((a > b) == (sign > 0))
        op = event(sim, sorted((a, b)), bit)
        rec = take(op, (0, 0, 2, 2, 4, 4) if strict else (0, 0, 2, 4))
        assert rec["outcome"] == ("strict" if strict else "odd")
    assert np.all(sim.load[:15] == 1)
    assert np.allclose(abs(sim.hands[list(TRAIL)]), E4, rtol=0, atol=2e-12)
    probe = event(sim, CHECK, int(probe_sign > 0))
    contrasts = []
    stopped = False
    for f in FACES:
        assert sim.electric[probe.index] == 0
        op = law.Opportunity("face", f, 0)
        assert sim.actors(op)[0] not in CHECK
        contrasts.append(int(sim.cycles[:, f] @ sim.electric))
        rec = take(op, (int(f == block), 0, 0, 0, 0))
        assert rec["outcome"] == (
            "waiting" if f == block else "stable" if stopped else "released"
        )
        stopped |= f == block
    if block is None:
        assert contrasts == [3 * sign * x for x in (1, -1, -1, 1, -1)]
    e = int(sim.electric[probe.index])
    assert e == (0 if stopped else -sign)
    rec = take(probe, (0, 0, 2, 4))
    bill = 1 + 2 * probe_sign * e
    assert rec["outcome"] == "odd" and rec["after"]["reserve2"] == [9 - bill] * 2
    drain = event(sim, CHECK, 0, "reserve")
    paid = sum(take(drain, (0, 0))["outcome"] == "transferred" for _ in range(4))
    assert paid == 3 - bill
    last = event(sim, STOP, 0)
    word.append(last)
    assert [sum(h in sim.actors(op) for op in word) for h in (6, 15, 16)] == [7, 7, 1]
    tags, ready, collapsed = terminal(sim, last, probe_sign)
    hit = lottery(tuple(word)) * probability * ready
    assert hit > 0
    details = dict(
        contrasts=contrasts,
        incoming=e,
        crossing_work=bill,
        halves_paid=paid,
        approved=ready,
        log10_hit=float(np.log10(hit)),
    )
    return tags, details, collapsed, bills


def panels(t, matched):
    result = {}
    blank = None
    baseline = None
    sharp = None
    for sign in (1, -1):
        for block in (*FACES, None) if t > 0 else (5, None):
            rates = []
            for k in range(4):
                tags, info, other, bills = path(sign, block, k, t)
                # Joint reversal leaves each price on every selected offer unchanged.
                assert matched.setdefault((sign * t, block), bills) == bills
                if baseline is None:
                    baseline = other
                np.testing.assert_allclose(other, baseline, atol=2e-12, rtol=0)
                if not k:
                    first = info
                assert same(info, first)
                rates.append(tags)
            rates = np.array(rates)
            x = rates[:, 0] - rates[:, 3]
            z = complex(x[0] - x[2], x[1] - x[3]) / 2
            assert abs(z) > 0.05
            if blank is None:
                blank = z
            np.testing.assert_allclose(
                z / blank, np.exp(-5j * info["incoming"] / 18), rtol=0, atol=2e-12
            )
            np.testing.assert_allclose(
                x, [z.real, z.imag, -z.real, -z.imag], rtol=0, atol=2e-12
            )
            upper, _, _, _ = path(sign, block, None, t)
            if sharp is None:
                sharp = upper
            np.testing.assert_allclose(upper, sharp, atol=2e-12, rtol=0)
            name = f"{sign:+d} " + (f"wait {block}" if block else "all")
            result[name] = dict(
                **info, X=x.tolist(), relative_angle=float(np.angle(z / blank))
            )
            if block is None:
                result[name]["tags16"] = rates.tolist()
    return dict(upper16=sharp.tolist(), panels=result)


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    matched = {}
    return dict(double=panels(1, matched), vacancy=panels(-1, matched))


def verify():
    result = collect()
    assert same(result, json.loads(OUT.read_text()))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(verify()["double"]["panels"]["+1 all"])
