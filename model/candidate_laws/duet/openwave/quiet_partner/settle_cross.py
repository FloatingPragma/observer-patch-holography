"""Settlement and exposure through first departure for the four placements.

No samples. Excluding faces is a condition on observed histories. It does
not remove any contact from the lottery, repair graph or journal delivery.
"""

from copy import deepcopy
from itertools import product
import json
from math import pi
from pathlib import Path

import numpy as np
from model.candidate_laws.duet.receipts import same
from . import settle

OUT = Path(__file__).with_suffix(".json")
EXCLUDED = {4, 5}
LABELS = {5, 10, 12, 13}


def support(sign, source, other):
    sim, adj, diameter = settle.opening(sign, source, other)
    arrive, approved, launch = settle.support(sim, sign, source, other)
    edges = set(map(tuple, sim.mesh.pair.tolist()))
    assert len(edges) == 30 and len(adj) == 20 and diameter == 5
    assert all(len(v) == 3 for v in adj)
    assert {tuple(sorted((a, b))) for a, nb in enumerate(adj) for b in nb} == edges
    assert all(len(face) == 5 for face in sim.face_homes)
    assert {
        i
        for i, homes in enumerate(sim.face_homes)
        if {0, 6}.intersection(homes) and LABELS.intersection(homes)
    } == EXCLUDED
    assert all(not ({0, 6} & set(arc) and LABELS & set(arc)) for arc in edges)
    # The moved labels can be seen directly in face inputs. They are never
    # a direct 0 or 6 load or reserve partner. All quiet turns stay upper.
    for port in set(sim.mesh.port):
        v = settle.law.pulse(port, pi / 6)
        settle.check(v @ settle.law.DOUBLET, settle.law.DOUBLET @ v)
    assert sim.total() == arrive.total() == 134
    for current in (sim, arrive):
        assert sum(current.load - 1) == -4 * sign
        assert sum((current.load - 1) ** 2) == 6
        assert sum(current.reserve2) + 2 * (current.electric @ current.electric) == 122
    assert sim.reserve2.sum() == 122 and arrive.reserve2.sum() == 120
    assert arrive.electric[settle.event(sim, (0, 6), 0).index] == -sign

    # Additional equal signed contacts away from 15 may occur. Check every
    # one, including 1–5 and 12–13. There is no work meter on quiet turns.
    quiet = []
    for a, b in sorted(edges):
        if sim.load[a] != 1 - sign or sim.load[b] != 1 - sign:
            continue
        quiet.append([a, b])
        for current, bit in product((sim, arrive), (0, 1)):
            trial = deepcopy(current)
            row, reports = trial.compare(
                settle.event(trial, (a, b), bit), settle.Branch((0, 0))
            )
            assert row["outcome"] == "quiet" and len(reports) == 2
            assert settle.key(trial) == settle.key(current)
            settle.check(trial.hands[[a, b], :3], 0)
    expected = [[1, 5], [5, 15]] if other == 5 else []
    if source == 10:
        expected.append([10, 15])
    if (source, other) == (12, 13):
        expected.append([12, 13])
    assert quiet == expected
    # Verify each actual terminal orientation and its integer receipt at 6.
    for bit in (0, 1):
        trial = deepcopy(arrive)
        row, reports = trial.compare(
            settle.event(trial, (6, 15), bit), settle.Branch((0, 0))
        )
        assert row["outcome"] == "strict" and reports[4]["home"] == 6
        assert reports[4]["kind"] == "phase" and reports[4]["analyser"] == "native"
        assert trial.reserve2[[6, 15]].tolist() == [7, 7]
        assert trial.electric[settle.event(trial, (6, 15), bit).index] == -sign
        assert sum(trial.load - 1) == -4 * sign and sum((trial.load - 1) ** 2) == 4
    return sim, arrive, quiet, approved, launch


def clocks(sim, arrive, sign, approved, launch):
    """Sum first exits with and without either of the revealing face questions."""
    # When excluding 4 and 5 from opening onward, a refused offer on such a
    # face is also a failure. Every approved one was included in approved.
    prior = 0.0
    mask = ask = 0.0
    for op, p in settle.SETTINGS:
        actors = sim.actors(op)
        if 6 in actors:
            ask += float(p)
        if op.kind == "face" and op.index in EXCLUDED:
            assert 6 in actors
            mask += float(p)
            ready = [
                sim.readiness_amplitudes(sim.store_levels(h))[0][0 if h == 0 else 4]
                for h in actors
            ]
            prior += float(p) * (1 - np.prod(ready))
    settle.check([ask, mask], [165 / 1200, 50 / 1200])
    p, (r, w) = arrive.readiness_amplitudes(arrive.store_levels(6))
    d = p[4]
    eta = 13 * d / 165
    ready = settle.cp(np.diag(r[:3]))
    wait = settle.cp(np.diag(w[:3]))
    u = settle.law.pulse(0, -sign * pi / 6)[:3, :3]
    hold = settle.cp(u.conj().T)
    first = settle.ray(arrive.hands[6, :3]).ravel()
    survive = wait + (1 - 4 * eta) * ready + eta * hold @ ready

    def paths(exclude):
        step = survive - exclude * (ready + wait)
        assert max(abs(np.linalg.eigvals(step))) < 1
        visits = np.linalg.solve(np.eye(9) - step, first)
        per_setting = eta * np.trace((ready @ visits).reshape(3, 3)).real
        removed = exclude * np.trace(visits.reshape(3, 3)).real
        settle.check(removed + 3 * per_setting, 1)
        return dict(
            strict=float(2 * per_setting),
            refund=float(per_setting),
            excluded=float(removed),
        )

    full = paths(0)
    settle.check(full["strict"], 2 / 3)
    return dict(
        launch=launch,
        launch_excluding_prior_faces=float(launch * approved / (approved + prior)),
        first_exit_per_ready=float(3 * eta),
        per_launch=full,
        per_launch_excluding_faces=paths(mask / ask),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    panels = []
    reference = {}
    for sign, source, other in product((1, -1), (10, 12), (5, 13)):
        sim, arrival, quiet, approved, launch = support(sign, source, other)
        rates = clocks(sim, arrival, sign, approved, launch)
        if sign not in reference:
            reference[sign] = rates
        assert same(rates, reference[sign])
        state = settle.settlement(sign, source, other)
        # Each single-to-defect edge permits exactly one excursion. The two
        # fixed strict pairs and all equal signed edges are internal.
        assert state["away"] == 6 * 3 - 2 * (2 + len(quiet))
        assert state["can_cancel"] == state["blank"] + state["away"]
        panels.append(
            dict(
                sign=sign,
                source=source,
                other=other,
                quiet_opponents=quiet,
                settlement=state,
            )
        )
    for left, right in zip(panels[:4], panels[4:], strict=True):
        assert left["settlement"] == right["settlement"]
    return dict(
        initial_squared_load=6,
        initial_half_reserve=122,
        surviving_opposite_count=4,
        excluded_faces=sorted(EXCLUDED),
        common_rates_by_sign={str(k): v for k, v in reference.items()},
        panels=panels,
    )


def verify():
    result = collect()
    assert same(result, json.loads(OUT.read_text()))
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
