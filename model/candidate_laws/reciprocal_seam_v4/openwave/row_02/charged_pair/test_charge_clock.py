"""Audit the charge-only prices and exclude a rescaled duration clock."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pytest

from .... import dynamics
from ....runner import check
from . import charge_clock as m
from .meter import iv

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
REF, LINES, SIGNS = [json.loads((m.charge.ROOT / f).read_bytes())["panels"]
                     for f in m.INPUTS[:3]]


def test_replay_and_charge_contrast():
    check(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    with pytest.raises(ValueError, match="banks"):
        m.estimate([m.N]*7, np.eye(6))
    for key, result in DATA["panels"].items():
        ref = REF[key]
        inv = np.linalg.inv(np.vstack([np.ones(6), ref["response"][:5]]))
        held = ref["response"][5] @ inv
        assert np.all(np.array(result["radius"]) < [.00481, .00494, .000477])
        for label, trial in result["trials"].items():
            y = np.array(trial["yes"])/m.N
            assert abs(held @ np.r_[1, y[:5]] - y[5]) < .000006
            k, d, delta = trial["prices"]
            assert abs(d-k-delta) < 1e-12
            assert abs(delta)-result["radius"][2] > .00129
            assert abs(k-SIGNS[key][label]["source_excess"]) < .00037
        a, b = [result["trials"][name]["prices"][2] for name in ("plus", "minus")]
        assert a*b < 0


def test_independent_repeat_calibration_and_catalogue_sign():
    # Keep the original sweep-line comparison. Replace that calibration by
    # Bernhard's 72 stationary charge repeats on all three launches per panel.
    source = m.charge.ROOT / "rest_reference/charge_lift.json"
    repeat = json.loads(source.read_bytes())
    for key, result in DATA["panels"].items():
        ref = REF[key]
        fresh = repeat["panels"][key]
        assert fresh["setting"] == ref["setting"]
        q = np.array(fresh["phase_per_sweep"])
        p = np.array(ref["duration_per_count"])
        response = np.vstack([np.ones(6), ref["response"][:5]])
        contrast = q-q[0]-2*(p-p[0])
        coeff = np.linalg.solve(response.T, contrast)
        radius = (2*fresh["phase_radius"] + 4*ref["duration_radius"]
                  + m.charge.BUDGET*np.linalg.norm(coeff[1:], 1) + 1e-9)
        for t in result["trials"].values():
            # The index uses K-D. These banks store D-K.
            estimate = coeff @ np.r_[1, np.array(t["yes"][:5])/m.N]
            assert abs(estimate+t["prices"][2]) < 1e-10
            assert abs(estimate)-radius > .0008


def test_native_terminal_banks_without_stationary_assumption():
    # Evaluate each post-answer copy in the six-word basis with explicit waits.
    for key, result in DATA["panels"].items():
        s, _ = m.charge.launch_floor.setup(REF[key]["setting"])
        _, u, _ = m.charge.lapse.visits(s)
        a = s.launch()
        b = np.eye(6)[s.words.index(tuple(np.roll(s.initial, 1)))]
        at_a = np.array(s.words)[:, 0] == 5
        for label, x in zip(m.ARMS, (a, (a+1j*b)/np.sqrt(2), (a-1j*b)/np.sqrt(2)), strict=True):
            rho = np.zeros_like(u)
            for w in m.charge.lapse.blind():
                rho += w*np.outer(x, x.conj())
                x = u @ x
            q = np.diag(at_a.astype(float))
            obs = [np.trace(q @ rho).real]
            for first, delay in ((q, 7), *[(np.eye(6)-q, n) for n in (7, 8, 9, 5)],
                                 (q, 2), (q, 6)):
                v = np.column_stack([s.evolve(delay, v) for v in np.eye(6)])
                after = v @ first @ rho @ first @ v.conj().T
                obs.append(np.trace(q @ after).real)
            bank = np.array(result["trials"][label]["yes"])/m.N
            assert np.max(abs(bank-obs)) < m.charge.ERROR


def test_halving_exchange_changes_the_first_return(monkeypatch):
    monkeypatch.setattr(dynamics, "RATE", dynamics.RATE/2)
    for r in REF.values():
        s, _ = m.charge.launch_floor.setup(r["setting"])
        active = np.array(s.words)[:, 0] == 5
        a, b = np.eye(6)[active]
        for x in ((a+b)/np.sqrt(2), (a-b)/np.sqrt(2)):
            assert np.linalg.norm(s.evolve(2, x)[active])**2 > .72


def band(x, error):
    return iv.mpf(x) + iv.mpf([-1, 1])*error


def returns(weights, angles, length):
    """Bounds in each neutral parity. An unknown mixture stays in their hull."""
    for start in (0, 3):
        q = weights[start:start+3]
        a = angles[start:start+3]
        yield sum(x*x for x in q) + sum(
            2*q[i]*q[j]*iv.cos(length*(a[j]-a[i])) for i, j in combinations(range(3), 2)
        )


def test_any_launch_and_any_short_branch_duration_scale():
    lo, hi = iv.mpf("1.055"), iv.mpf("1.09")
    for key, r in REF.items():
        q = [band(x, m.charge.ERROR) for x in r["response"][0]]
        assert min(x.a for x in q) - 2*(.17**10+1e-10) > .08
        line = LINES[key]
        k = [band(x, iv.mpf("1e-10")) for x in line["even_phase"] + line["odd_phase"]]
        d = [2*band(x, r["duration_radius"]) for x in r["duration_per_count"]]
        for x in (d, k):
            for start in (0, 3):
                assert min((x[i+1]-x[i]).a for i in (start, start+1)) > 0
                assert (x[start+2]-x[start])*hi < iv.pi
        # The return falls strictly up to a total within-parity spread of pi.
        first = list(returns(q, k, 1))
        assert min(z.a for z in first) > .25 and max(z.b for z in first) < .2505
        assert min(z.a for z in returns(q, d, lo)) > .256
        assert max(z.b for z in returns(q, d, hi)) < .244
        third = list(returns(q, k, 3))
        floor = min(z.a for z in third)
        for i in range(1055, 1090):
            scale = iv.mpf([i, i+1])/1000
            assert max(z.b for z in returns(q, d, 3*scale)) < floor-.028

        # No preparation weights enter the prediction. Check the joint counts.
        for trial in DATA["panels"][key]["trials"].values():
            y = np.array(trial["yes"])/m.N
            assert y[0] > .26
            for observed, allowed in zip(y[-2:], (first, third), strict=True):
                assert min(z.a for z in allowed)-.00008 < observed/y[0]
                assert max(z.b for z in allowed)+.00008 > observed/y[0]
