"""Predict unscheduled cancellation, receiver work and the next answer from a common preparation."""

import json
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import event, pair_branches
from ..receipts import same
from . import second_question as quiet

RECEIPT = Path(__file__).with_suffix(".json")


def measure(sim, rho):
    """Sum the joint branch probabilities, including both work and both phase answers."""
    p, (amp, _) = sim.readiness_amplitudes(sim.store_levels(0))
    after = p * np.exp(-law.BETA / 2)
    w = quiet.OFFER / float(quiet.touch(sim, {6}))
    assert abs(2 * w - 26 / 165) < 1e-14
    density = np.kron(np.pad(rho, (0, 2)), np.diag([1, 0, 0, 0, 0]))
    score_one = payout = second = 0.0
    work = np.zeros(3)
    for bit in (0, 1):
        op = event(sim, (0, 6), bit)
        u = law.pulse(int(sim.mesh.port[op.index]), (2 * bit - 1) * np.pi / 6)
        action = u[1:3, :3] @ np.diag(amp[:3])
        score_one += np.trace(action @ rho @ action.conj().T).real / 2
        branches, row = pair_branches(sim, op)
        assert row["outcome"] == "strict"
        assert row["after"]["load"] == [1, 1]
        assert row["before"]["reserve2"] == [6, 6] and row["after"]["reserve2"] == [7, 7]
        assert abs(row["after"]["electric"][0]) == 1
        # The next readiness at 6 is evaluated directly on the final branch operator.
        effect = np.kron(np.eye(5), np.diag(after))
        total = 0.0
        for key, k in branches.items():
            result = k @ density @ k.conj().T
            mass = float(np.trace(result).real)
            total += mass
            if key[:2] != (0, 0):
                continue
            work[key[3]] += w * mass
            payout += w * mass
            second += w * float(np.trace(effect @ result).real)
        assert abs(total - 1) < 1e-12
    second += (1 - payout) * p[0]
    q = float(p[:3] @ rho.diagonal().real)
    predicted = 2 * w * p[0] * q
    r = float(score_one / q)
    noise = (1 - law.STRENGTH) / 3
    assert abs(payout - predicted) < 1e-12
    np.testing.assert_allclose(
        work, predicted * (noise + law.STRENGTH * np.array([1 - r, r, 0])), rtol=0, atol=1e-12
    )
    inferred = (work[1] / payout - noise) / law.STRENGTH
    on_hit = inferred * after[1] + (1 - inferred) * (after[0] + after[4]) / 2
    assert abs(second - (payout * on_hit + (1 - payout) * p[0])) < 1e-12
    return dict(
        earlier_ready=q, released=payout, joint_work=work.tolist(),
        work_one_given_release=float(work[1] / payout), score_one=r,
        next_given_release=float(on_hit), second=float(second),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    rows = []
    for third in (4, 1, 13):
        for t in (1, -1):
            sim = quiet.opening(6, third, t, opposite=True)
            miss, kernel = quiet.precursor(sim, 6)
            other, null = quiet.precursor(quiet.opening(6, third, t), 6)
            assert miss == other and np.array_equal(kernel, null)
            values = [measure(sim, quiet.prior(phase, miss, kernel)) for phase in (1j, -1j)]
            contrast = {k: float(values[0][k] - values[1][k]) for k in values[0] if k != "joint_work"}
            assert (abs(contrast["released"]) > 1e-12) == (third == 4)
            assert abs(contrast["work_one_given_release"]) > 1e-4
            if t < 0:
                assert same(values, rows[-1]["arms"])
            rows.append(dict(third=third, sign=t, arms=values, contrast=contrast))
    return dict(rows=rows)


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Joint release, work and clock comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
