"""Check fresh copies, local exterior reports and the two changes of sign."""

import numpy as np

from . import exit as survey
from . import stress
from .frames import read


def test_local_absence_does_not_tag_survivor():
    reg = stress.panel()
    names, edges, rows = reg
    inside, graph = survey.region(reg)
    exterior = set(graph) - set(inside)
    assert sorted(names[i] for i in exterior) == [787, 796, 1104, 1105, 1112, 1114]
    for f in stress.selected(rows, edges):
        sector = stress.probe(reg, f, stress.MAIN)
        shots = []
        # Across all starting positions in this sector, even the
        # exterior-oriented links agree within the surviving branch.
        for w, v in zip(sector.words, sector.fluxes, strict=True):
            if w.index(5) in inside:
                assert all(w[i] == 4 for i in exterior)
                shots.append(
                    tuple(
                        e
                        for (a, b), e in zip(sector.edges, v, strict=True)
                        if {a, b} & exterior
                    )
                )
        assert len(shots) == 9 and len(set(shots)) == 1


def test_exit_receipt():
    saved = read("world/exit.json")
    record = survey.report()
    out = record.copy()
    assert out.keys() == saved.keys()
    numeric = (
        "exited_sum_by_J",
        "tracked_sum",
        "mixture_sum_difference",
        "central_exit_by_J",
        "mixture_central_difference",
    )
    for k in numeric:
        np.testing.assert_allclose(out.pop(k), saved.pop(k), atol=2e-12, rtol=0)
    assert out == saved
    assert out["contacts_per_list"][str(out["home"])] == 3
    assert out["lists"] == [1, 2, 3, 6, 16]
    x = record["mixture_central_difference"]
    assert x[1] > 5e-5 and x[2] < -2e-5
    y = record["mixture_sum_difference"]
    assert abs(y[1]) < 1e-11 and y[2] > 1.55e-5 and y[4] < -2.56e-4
