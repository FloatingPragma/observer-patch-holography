"""Audit physical voltage preparation, equal exposure and the two arrival controls."""

import numpy as np
from numpy.testing import assert_allclose as close
import pytest

from model.candidate_laws.reciprocal_seam.electric import ElectricField, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import force as f


@pytest.mark.parametrize("vacant", [False, True])
@pytest.mark.parametrize("sign", [-1, 0, 1])
def test_one_electrode_transfer_and_actual_dressed_routes(sign, vacant):
    source = f.source
    squares, trace, closed = f.install(sign, vacant)
    base = f.install(0, vacant)[0]
    assert len(trace) == 27 and len(closed) == (25 if vacant else 24)
    assert np.all(np.diff(np.array(squares)-base) == 6*sign)
    edges = (*source.plan(True, vacant)[0], *f.BRIDGES)
    path = source.source(True)[0]
    first = source.launches(True, vacant)[0]
    words = {**first.labels, 51: 1, 317: 1}
    meter = ElectricField(edges, first.flux)
    for i, j, old, new, cost in trace:
        if i is not None:
            move = swap_term(words[i], words[j], meter.read(i, j))
            assert move.prior_flux == old and move.flux == new
            meter.apply_term(i, j, move)
            words[i], words[j] = move.left, move.right
        meter.step()
        assert sum(meter.read(i, j)**2 for i, j in edges) == cost
    # Propagate all five paths without using an inferred mass or pulse phase.
    phases = []
    for destination, route in enumerate(f.routes()):
        copy = words.copy()
        tracker = ElectricField(edges, {e: meter.read(*e) for e in edges})
        old = 0
        total = 0
        for site in route:
            if site != old:
                i, j = path[old], path[site]
                move = swap_term(copy[i], copy[j], tracker.read(i, j))
                tracker.apply_term(i, j, move)
                copy[i], copy[j] = move.left, move.right
            old = site
            tracker.step()
            total += sum(tracker.read(i, j)**2 for i, j in edges)
        assert old == 2*destination and copy[path[old]] == 5
        phases.append(total)
    assert phases == [2*sum(squares)]*5
    output = f.launch(squares)
    close(output[0]/output[0, 0], np.rint(f.R*np.sqrt(5)), atol=1e-14)
    close(output @ output.conj().T, np.eye(5)/5, atol=1e-14)


def test_current_and_count_inference():
    result = f.run()
    lo, hi = result["edge"]
    assert .04 < lo < 1/24 < hi < .043
    for panel in result["panels"]:
        s, n, prep = panel["source"], panel["duration"], panel["preparation"]
        drift = f.trial(1/24, s, n, prep)
        close(panel["mean"], drift, atol=result["radius"])
        if "forecast" in panel:
            a, b = panel["forecast"]
            assert a <= drift <= b
    assert result["panels"][-1]["mean"] > .05
    assert result["panels"][-2]["mean"] > .05
    close(result["layers"], [-.0353837445, -.6538882552], atol=1e-9)
    with pytest.raises(ValueError):
        f.install(2, True)
