from functools import partial
from itertools import product
from math import cos, log, pi, sin, sqrt
from pathlib import Path
from subprocess import check_output
import json
import os

import numpy as np
import pytest

from . import measure, order, oriented, sectors, service
from .. import law, return_net


def test_removed_clock_and_conditional_references():
    found = set()
    for name, scores in sectors.sectors():
        assert sum(y-d for _, y, d in scores) > .20
        found.add(name)
    assert found == {"small", *measure.NAMED, "others"}
    for i, g in product(law.PORTS, (-1, 1)):
        p = law.V[i]
        group = [v for v in law.V if 0 < g*(v@p) < .9]
        assert len(group) == 5
        assert np.linalg.norm(np.mean(group, axis=0)-p*g/sqrt(5)) < 1e-14


def test_modular_action_matches_all_public_questions():
    # Build the two density matrices before the final question. Evolve by their
    # actual spectral powers without using a coordinate rotation formula.
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    observables = np.einsum("ji,ikl->jkl", law.V, pauli)
    time = pi/(5*log((3+sqrt(5))/2))
    columns = law.V@law.U.T
    weights = abs(columns).sum(axis=1)
    for i, j in product(law.PORTS, repeat=2):
        if j in (i, law.network.opp[i]):
            continue
        g = law.network.side(i, j)
        reference = (np.eye(2)+g*observables[i]/sqrt(5))/2
        eigen, basis = np.linalg.eigh(reference)
        step = (basis*eigen**(1j*time))@basis.conj().T
        a = i if g > 0 else law.network.opp[i]
        v = j
        state = (np.eye(2)+observables[v])/2
        for n in range(1, 11):
            state = step@state@step.conj().T
            if n % 2:
                table = service.odd(a, v)
            else:
                v = service.ends(a, service.odd(a, v))[1]
                table = law.SIGN[v]
            means = columns@table/weights
            actual = np.trace(observables@state, axis1=1, axis2=2)
            assert np.max(abs(actual-means)) < 1e-13
        assert v == j


def test_reference_coarsening_and_phase_conversion():
    gaps = []
    for include_aligned in (False, True):
        for i, g in product(law.PORTS, (-1, 1)):
            p = law.V[i]
            rows = [v for v in law.V if g*(v@p) > 0 and
                    (include_aligned or abs(p@v) < .9)]
            mean = np.mean(rows, axis=0)
            r = float(mean@(g*p))
            assert np.linalg.norm(mean-g*r*p) < 1e-14
            ratio = (1+r)/(1-r)
            expected = 2+3/sqrt(5) if include_aligned else (3+sqrt(5))/2
            assert abs(ratio-expected) < 1e-13
            if (i, g) == (0, 1):
                gaps.append(log(ratio))
    narrow, wide = gaps
    assert abs(pi/(5*narrow)-.6528502605272993) < 1e-14
    assert abs(pi/(5*wide)-.5207943242858372) < 1e-14
    for turns in (1, 2, 5, 10):
        time = turns*pi/(5*narrow)
        assert abs(np.exp(1j*time*narrow)-np.exp(1j*(time*narrow/wide)*wide)) < 1e-13
        assert abs(np.exp(1j*time*narrow)-np.exp(1j*time*wide)) > .1


def test_equal_qubit_mixtures_need_the_extra_record():
    p, v = law.V[[0, 1]]
    aligned = (order.turn(p, p)+order.turn(-p, -p))/2
    oblique = (order.turn(p, v)+order.turn(-p, -v))/2
    assert np.linalg.norm(aligned) < 1e-14
    assert np.linalg.norm(oblique-sin(pi/5)*np.cross(v, p)) < 1e-14
    assert np.linalg.norm(oblique) > .5


@pytest.mark.parametrize("level", [0, 1])
def test_sign_selection_and_schedules(level):
    seed = 123456
    reply = partial(service.service, align=True)
    changes = []
    for i in range(3):
        pages, logs, _ = return_net.settle(level, seed, 1, i, service=reply)
        changes.append(law.network.digest(pages, logs))
    assert len(set(changes)) == 1
    assert changes[0] != measure.independent((level, seed))[1]
    root = os.environ.get("OPH_REPLAY_KERNEL")
    if root and Path(root, "janus.js").is_file():
        with service.install(root, align=True) as script:
            rows = check_output(["node", str(script), str(level), str(seed), "3"]).splitlines()
            for i, row in enumerate(rows):
                if json.loads(row) != measure.independent((level, seed+i), align=True):
                    raise ValueError(f"Divergent replay {level} {i}")


def test_separate_intervals_at_each_sender():
    cases = {}
    records = oriented.records()
    assert len(records) == 2
    for level, record in enumerate(records):
        assert record["level"] == level
        assert (record["first"], record["count"]) == oriented.RELEASES[level]
        assert len(bytes.fromhex(record["digest"])) == 32
        assert record["panels"] == {k: len(v) for k, v in measure.panels(level).items()}
        totals = {name: [0, 0] for name in record["panels"]}
        for name, _, slot, rows in record["rows"]:
            totals[name][slot] += sum(row[-1] for row in rows)
        for name, batches in totals.items():
            assert batches == [record["count"] * record["panels"][name]]*2
        for key, (n, d, scores, ok, bad) in oriented.groups(record):
            name, mode, slot, g = key
            assert key not in cases
            cases[key] = n
            x, y, z = measure.target(mode, slot)
            assert max(abs(u-v) for u, v in zip(scores, (x, g*y, z), strict=True)) <= d
            assert bad == 0
            if slot and mode in ("reverse", "forward"):
                assert ok > 0
            if slot and mode == "once":
                assert g*scores[1] > d
                lower = 3/law.S*((scores[0]-d)*cos(pi/5)+(g*scores[1]-d)*sin(pi/5))
                assert lower > 0
    assert len(cases) == 64
    for name, mode, _, g in cases:
        assert cases[name, mode, 0, g] == cases[name, mode, 1, g]
