import json
import math

import numpy as np
import pytest
from scipy import sparse
from scipy.sparse.csgraph import shortest_path
from scipy.sparse.linalg import spsolve
from scipy.stats import binom

from model.executable_model.carrier import federation
from .__main__ import HERE
from .apparatus import displacement_probability, finite_age_field, green


def test_direct_grounded_graph_and_first_visit():
    half = 4
    d, _ = displacement_probability()
    for dim in (2, 3):
        n = 2*half-1
        t = sparse.diags((-np.ones(n-1), 2*np.ones(n), -np.ones(n-1)), (-1, 0, 1))
        op = sum(sparse.kron(sparse.eye(n**i), sparse.kron(t, sparse.eye(n**(dim-i-1))))
                 for i in range(dim)).tocsc()*d
        origin = (0,)*dim
        target = tuple(range(dim))
        ix = lambda point: np.ravel_multi_index(tuple(v+half-1 for v in point), (n,)*dim)
        s, y = ix(origin), ix(target)
        impulse = np.zeros(n**dim)
        impulse[s] = 1
        assert spsolve(op, impulse)[y] == pytest.approx(green(half, d, origin, target), abs=1e-13)
        # An absorbing detector at y reads a first-visit probability on the remaining sites.
        keep = np.arange(n**dim) != y
        hits = spsolve(op[keep][:,keep], -op[keep,y].toarray().ravel())
        expected = green(half, d, origin, target)/green(half, d, target, target)
        assert hits[np.flatnonzero(np.where(keep)[0] == s)[0]] == pytest.approx(expected, abs=1e-13)
        forward, _, tail = finite_age_field(half, d, [target])
        assert abs(forward[0]-green(half, d, origin, target)) < 1e-13 + tail


def test_native_records_and_separate_carriers():
    receipt = json.loads((HERE/"results.json").read_bytes())
    d = 1/12
    assert receipt["per_oriented_step_probability"] == pytest.approx(d, abs=1e-12)
    for level, row in enumerate(receipt["boards"]):
        b = federation(level)
        physical = set(b.seams)
        guides = row["guides"]
        assert len(set().union(*map(set, guides))) == 3*len(guides[0])
        half = row["collector_half_distance"]
        origins = [guide[half] for guide in guides]
        hops = shortest_path(b.adjacency(), directed=False, unweighted=True, indices=origins)
        separations = [int(hops[i,origins[j]]) for i in range(3) for j in range(i+1,3)]
        assert (min(separations), max(separations)) == ((9,11), (8,23), (22,27))[level]
        pos = [half]*3
        for a, parity, u, v, sign, first, second, *destination in row["representative_offers_and_committed_sign_destinations"]:
            low = pos[a] if pos[a]%2 == parity else pos[a]-1
            assert (u,v) == tuple(guides[a][low:low+2])
            assert tuple(sorted((u,v))) in physical and first+second == 1 and sign in (-1,1)
            pos[a] = low+second
            assert pos == destination
        # Independent complete-walk trials, with their finite sample acceptance interval.
        target=(1,0,0)
        prob=green(half,d,(0,0,0),target)/green(half,d,target,target)
        counter=row["trajectories"]
        lo,hi=binom.interval(1-.001/3,counter["launches"],prob)
        assert lo <= counter["hit_adjacent"] <= hi


def test_all_observer_intervals_and_dimension_control():
    receipt = json.loads((HERE/"results.json").read_bytes())
    for board in receipt["boards"]:
        for name, ray in board["rays"].items():
            expected = ray["exact_lattice_to_continuum_drop_ratio"]
            for lab in ray["simulated_labs"]:
                for point, value in zip(lab["observations"], ray["expected_visits"], strict=True):
                    for meter in ("clock_visits_interval", "direct_visits_interval"):
                        lo, hi = point[meter]
                        assert lo < value < hi
                for i,row in enumerate(lab["normalized_drops_to_last"]):
                    for lo,hi in row.values():
                        assert lo < expected[i] < hi
                        if name == "10":
                            assert lo > 1
            # The continuum formula is a separate test; the coarsest axial drop resolves a correction.
            if name != "10" and board["cells"] >= 80:
                assert max(abs(q-1) for q in expected) < .01
            if name == "100" and board["cells"] == 20:
                assert expected[0] > 1.05
        assert math.isclose(board["rays"]["100"]["coordinates"][-1][0],
                            (6,16,32)[(20,80,320).index(board["cells"])])
