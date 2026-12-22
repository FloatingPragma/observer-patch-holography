"""A native Duet refund after restoring the writing. No sampled histories."""

from copy import deepcopy
from math import prod
import numpy as np

from model.candidate_laws.duet import candidate as d
from model.candidate_laws.duet.openwave.calorimeter.flight import apparatus
from model.candidate_laws.duet.openwave.loop import move
from model.candidate_laws.duet.quantum.instrument import Branch, event, pair_branches


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-12, rtol=0)


def density(v):
    return np.outer(v, v.conj())


def prepare():
    loads = np.ones(20, int)
    loads[[0, 1, 4, 7]] = [2, 0, 0, 2]
    s = d.ExponentialRepair(loads, *d.graph())
    s.reserve2.fill(6)
    s.reserve2[1] = 7
    s.hands[:] = np.eye(5)[4]
    s.energy2 = s.total()
    strict = event(s, [4, 7], 0)
    s.compare(strict, Branch((0, 0, 2, 2, 4, 4)))
    for i, j in [(7, 16), (16, 6), (1, 0)]:
        r, _ = s.compare(
            event(s, sorted((i, j)), int(i > j), "reserve"), Branch((0, 0))
        )
        assert r["outcome"] == "transferred"
    s.compare(move(s, 0, 4, 1), Branch((0, 0, 2, 4)))
    assert s.electric[strict.index] == 1
    assert tuple(s.reserve2[[4, 7]]) == (6, 6)
    return s


def contact(s, label):
    a, b = (4, 7) if s.load[4] == 2 else (7, 4)
    if label == "I":
        return event(s, [4, 7], 0, "reserve")
    if label == "H":
        return move(s, b, a, 1)
    assert (label, a) in (("F", 4), ("B", 7))
    return move(s, a, b, 1)


def advance(s, rho, label, retry, readout=None):
    op = contact(s, label)
    ops, post = pair_branches(s, op)
    if retry:
        # Three failed reply pairs are diagonal. Sum the complete geometric series,
        # including failures on which one of the two clocks advanced.
        fails = [k for marks, k in ops.items() if marks[:2] != (0, 0)]
        assert len(fails) == 3
        for k in fails:
            close(k, np.diag(np.diag(k)))
        f = sum(density(np.diag(k)) for k in fails)
        assert abs(f).max() < 1
        rho = rho / (1 - f)
    out = np.zeros_like(rho)
    for marks, k in ops.items():
        if marks[:2] == (0, 0):
            part = k @ rho @ k.conj().T
            out += part
            if readout is not None:
                readout[marks[2], marks[3]] += float(part.trace().real)
    assert s.apply(op) == post
    return s, out


def protocol(initial, word, retry):
    s = deepcopy(initial)
    sign, single = s.hands[[4, 7]]
    rho = density(np.kron(sign, single))
    ledger = []
    for mark in word:
        s, rho = advance(s, rho, mark, retry)
        ledger.append(
            (
                s.load[4],
                s.load[7],
                s.reserve2[4],
                s.reserve2[7],
                s.electric[event(s, [4, 7], 0).index],
            )
        )
    for reg in ("load", "reserve2", "electric"):
        assert np.array_equal(getattr(s, reg), getattr(initial, reg))
    success = float(rho.trace().real)
    assert success > 0
    if retry:
        close(success, 1)
    rho /= success
    local = np.trace(rho.reshape(5, 5, 5, 5), axis1=0, axis2=2)
    close(rho, np.kron(density(sign), local))
    if word in ("IIIII", "HFHBI"):
        close(local, density(single))
    post, next_yes = advance(deepcopy(s), rho, "F", False)
    assert tuple(post.reserve2[[4, 7]]) == (7, 7)
    p = float(next_yes.trace().real)
    weights = np.maximum(local.diagonal().real, 0)
    hazards = np.exp((d.GAMMA + d.SCORES - 6) / 16)
    close(p, weights @ hazards)
    # Count the first offer. Then complete it and compensate its two sign turns.
    detector = np.zeros((3, 5))
    s, rho = advance(s, rho, "F", True, detector)
    close(detector.sum(), 1)
    close(detector[2].sum(), (1 - d.STRENGTH) / 3 + d.STRENGTH * weights[3:].sum())
    for label in "HHB":
        s, rho = advance(s, rho, label, True)
    close(np.trace(rho.reshape(5, 5, 5, 5), axis1=1, axis2=3), density(sign))
    # The restored pure sign factors from 7. The next two contacts never involve 7.
    assert np.array_equal(initial.electric, s.electric)
    assert np.array_equal(initial.reserve2, s.reserve2)
    s.hands[4] = sign
    s.compare(move(s, 4, 0, 1), Branch((0, 0)))
    row, replies = s.compare(event(s, [0, 1], 0), Branch((0, 0)))
    assert row["outcome"] == "strict" and np.all(s.load == 1)
    assert max(abs(s.cycles.T @ s.electric)) <= 2 and replies[-1]["home"] == 1
    close(replies[-1]["probabilities"][4], 0.9993856645165662)
    return ledger, dict(
        prefix=success,
        prob=p,
        lower=float(weights[:3].sum()),
        mean=float(weights @ (1 / hazards)),
        weights=weights.tolist(),
        work3=float(detector[2].sum()),
        phase=detector.sum(axis=0).tolist(),
        terminal=replies[-1]["probabilities"],
    )


def direct(initial, word):
    """Use actual detector replies to check the fixed five-approval sample."""

    def labels(sim, op):
        for work in range(3):
            _, r = deepcopy(sim).compare(op, Branch((0, 0, work)))
            for tag, weight in enumerate(r[-1]["probabilities"]):
                if weight > 0:
                    yield work, tag

    states = [(1.0, initial)]
    for mark in word:
        outputs = []
        for p, s in states:
            op = contact(s, mark)
            samples = labels(s, op) if mark in "FB" else [()]
            for answers in samples:
                t = deepcopy(s)
                branch = Branch((0, 0, *answers))
                _, replies = t.compare(op, branch)
                mass = prod(
                    r["probabilities"][i]
                    for r, i in zip(replies, branch.indices, strict=True)
                )
                outputs.append((p * mass, t))
        states = outputs
    total = sum(p for p, _ in states)
    marginal = 0.0
    for p, s in states:
        row, r = s.compare(contact(s, "F"), Branch((0, 0)))
        assert row["after"]["reserve2"] == [7, 7]
        marginal += p * r[0]["probabilities"][0] * r[1]["probabilities"][0]
    return total, marginal / total


def witness(initial):
    """One supported six-approval branch. Selection here only checks support."""
    s = deepcopy(initial)
    mass = 1.0
    labels = [(), (2, 0), (), (1, 1), (), (1, 1)]
    for mark, outcomes in zip("IFHBHF", labels, strict=True):
        branch = Branch((0, 0, *outcomes))
        _, replies = s.compare(contact(s, mark), branch)
        mass *= prod(
            r["probabilities"][j] for r, j in zip(replies, branch.indices, strict=True)
        )
    assert replies[-1]["home"] == 4 and replies[-1]["answer"] == 1
    return mass


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    initial = prepare()

    _, adj, bound = apparatus()
    owners = [1 << h for h in range(20)]
    for _ in range(bound):
        owners = [
            m | owners[i] | owners[j] | owners[k]
            for m, (i, j, k) in zip(owners, adj, strict=True)
        ]
    assert set(owners) == {(1 << 20) - 1}
    assert d.sphere._consent(np.ones(20, int), np.array(adj).T, bound) == 0
    rows = {}
    for retry in (False, True):
        ref = None
        for word in ("IIIII", "HFHBI", "IFHBH"):
            ledger, report = protocol(initial, word, retry)
            if not retry:
                close(direct(initial, word), (report["prefix"], report["prob"]))
            if "F" in word:
                if ref is None:
                    ref = ledger
                assert ledger == ref
            rows[("retry/" if retry else "direct/") + word] = report
    close(rows["retry/IFHBH"]["prob"], 0.9499694626767625)
    close(rows["direct/IFHBH"]["prob"], 0.9508583398241823)
    close(rows["retry/HFHBI"]["phase"][1:3], [0, 0])
    assert 3.174e-5 < sum(rows["retry/IFHBH"]["phase"][1:3]) < 3.175e-5
    assert witness(initial) > 4.33e-7
    return rows


if __name__ == "__main__":
    import json

    print(json.dumps(verify(), indent=2))
