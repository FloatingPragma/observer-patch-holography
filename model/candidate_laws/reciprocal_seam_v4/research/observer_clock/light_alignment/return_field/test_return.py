"""Check the registered volume reference, travel test and full-space bounds."""

import networkx as nx
import numpy as np
import pytest
from scipy.linalg import expm

from ..joint_price import bath
from . import comparison, localization, reference


def test_whole_charges_recover_the_price_at_either_park():
    graph = nx.Graph([(0, 1), (1, 2), (2, 0), (2, 3), (0, 4), (3, 5)])
    weights = {0: 7, 1: 0, 2: 3, 3: 1}
    p = np.array([7, 0, 3, 1, 0, 0])/11
    # Compare directly with all pair prices from the ungrounded Green function.
    green = np.linalg.pinv(nx.laplacian_matrix(graph, nodelist=range(6)).toarray())
    diag = np.diag(green)
    costs = (diag[None, :]+diag[:, None]-2*green)/12
    expected = costs @ p-(p @ costs @ p)/2
    for park in (4, 5):
        settings = reference.schedule(graph, park, weights)
        for i, amount in settings.adjustment.items():
            value = costs[i, park]+amount/reference.UNIT-reference.BASE
            assert abs(value-expected[i]) < float(settings.error)+1e-14
    with pytest.raises(ValueError):
        reference.schedule(graph, 0, weights)
    with pytest.raises(ValueError):
        reference.schedule(graph, 4, {0: 1, 3: -1})


def test_heat_bound_against_complex_hops_and_a_field():
    graph = nx.cycle_graph(8)
    ticks = reference.TICKS
    prices = np.array([16, 16, 16, 17, 18, 19, 20, 20])*ticks//100
    lower = localization.ground(graph, prices)/ticks
    scalar = bath.G*nx.laplacian_matrix(graph).toarray()+np.diag(prices/ticks)
    assert .16 <= lower <= np.linalg.eigvalsh(scalar)[0]
    h = np.kron(np.diag(prices/ticks), np.eye(2))+np.diag([0, .35]*len(graph))
    h = h.astype(complex)
    for i, j in graph.edges:
        angle = .015*(i+1)
        u = expm(1j*angle*np.array([[1, 1j], [-1j, 0]]))
        x, y = np.eye(len(graph))[[i, j]]
        move = np.kron(y[:, None], np.eye(2))-np.kron(x[:, None], u.conj().T)
        h += bath.G*move @ move.conj().T
    values, vectors = np.linalg.eigh(h)
    high = 218*ticks//1000
    steps = 48
    bound = localization.leakage(graph, prices, {0, 1}, high, steps)
    measured = vectors[:4, values <= high/ticks]
    kernel = expm(-steps/8*(h-high/ticks*np.eye(len(h))))[:4, :4]
    assert 0 < np.linalg.norm(measured, 2)**2 <= np.linalg.eigvalsh(kernel)[-1] <= bound < 1
    with pytest.raises(ValueError):
        localization.leakage(graph, prices, set(), high)


def test_reference_and_controls_on_the_frozen_chart():
    run = comparison.experiment()
    assert sorted(run["parks"]) == [12, 18]
    assert run["reference"]["volume"]["contributors"] == 3342
    assert 0 < run["variation"] < .00006726
    for row in run["reference"].values():
        assert row["park_width"] < 1.5e-10
        assert row["controller_error"] < 5.21e-9
    result = run["result"]
    assert .147 < result["scalar"] < .148
    assert result["tree"] == [288, 290, 291, 480, 481, 482, 483]
    assert 0 < result["tree_ceiling"] < .02065 < .05
    assert result["trial_peak"] == 1430 and result["trial_tree"] < .000002
    assert result["flight"]["neighbour"] > .00455
    budget = result["sampling"]
    assert budget["stops"] == 31 and budget["matchings"] == 5
    assert budget["risk"] < .00338 and budget["register_copies"] < 16000
    control = result["control"]
    assert control["raised_ceiling"]-control["flat_static_floor"] < .00016
    assert .02714-1e-12 <= control["flat_static_floor"] < control["flat_static_ceiling"] < .02729
    assert .185 < result["lower"] <= .187
    assert set(result["rows"]) == {"volume", "ports", "observers"}
    for row in result["rows"].values():
        assert result["lower"] < row["upper"] < .21541
        assert row["charged_hit"] >= row["raised_hit"] > .0836 > .03
        assert row["control_upper"] < .17371 and row["control_hit"] > .75
        assert row["transverse_floor"] > .01323 and row["transverse_ceiling"] < .04547
        assert row["joint_flight"] > .0000318
    for hub, expected in zip(run["labels_after_arrival"], (.491627, .365065), strict=True):
        assert abs(hub["replay"][2]-expected) < .000001
        assert hub["radius"] < .015
