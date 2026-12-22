"""Audit every possible first action against the actual signed preparations."""

from copy import deepcopy

import numpy as np
import pytest

from model.candidate_laws.duet import candidate as duet

from . import fork_trial as trial, fork_clock as reader, flight


def expected(route, sigma, tau):
    a, b, c = route
    if 6 == b:
        return (a if sigma == tau else c), None
    if 6 == a:
        if sigma != tau:
            return b, None
        if c in (5, 7):
            return None, {0, 6, b, c, 1 if c == 5 else 4}
    return None, None


@pytest.mark.parametrize("name", flight.LAWS)
@pytest.mark.parametrize("route", trial.ROUTES)
def test_all_junctions(name, route):
    rng = np.random.default_rng(261129921)
    for tau in (-1, 1):
        hazards = []
        active = 0
        for sign in (-1, 1):
            law = trial.opening(name, route, sign, tau)
            for op in trial.booking(route, sign, tau):
                for _ in range(128):
                    r, _ = law.compare(
                        op,
                        rng,
                        analyser_override={h: np.eye(5) for h in law.actors(op)},
                    )
                    if r["outcome"] != "waiting":
                        break
                else:
                    pytest.fail("No booked contact")
            assert np.all(law.reserve2 == 6) and law.load[6] == 1 + sign
            assert np.linalg.norm(law.hands[:, :3]) < 1e-12
            turns = []
            releases = []
            # With all ready, apply the actual action for each orientation.
            for kind in ("load", "reserve", "face"):
                is_face = kind == "face"
                for i in range(len(law.face_homes) if is_face else len(law.mesh.pair)):
                    for choice in range(5 if is_face else 2):
                        op = duet.Opportunity(kind, i, choice)
                        check = deepcopy(law)
                        row = check.apply(op)
                        if row["before"] == row["after"]:
                            continue
                        if kind == "face":
                            assert row["outcome"] == "released"
                            releases.append(set(law.actors(op)))
                        else:
                            assert kind == "load" and row["outcome"] == "odd"
                            turns.append(next(h for h in law.actors(op) if h != 6))
            dest, face = expected(route, sign, tau)
            assert sorted(turns) == ([0] if dest is None else [0, dest])
            assert releases == ([] if face is None else [face] * 5)
            if releases:
                active = sign
            hazards.append(len(turns))
        assert (*hazards, active) in reader.CLASSES
