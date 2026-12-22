"""Independent path enumeration, raw code laws, receiver decisions and causal masks."""
from collections import deque
from itertools import product
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import binom

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import carrier


DATA = json.loads((Path(__file__).parent/"results.json").read_text())
BOARD = carrier.cell()


def hop_distances(start):
    depth = {start:0}
    queue = deque([start])
    while queue:
        v = queue.popleft()
        for w in BOARD.neighbours[v]:
            if w not in depth:
                depth[w] = depth[v]+1
                queue.append(w)
    return depth


def test_complete_geodesic_menu_and_arbitrary_order_cone():
    paths = set()
    for start in range(12):
        depths = hop_distances(start)
        levels = [(start,)]
        possible = {1<<start}
        for n in range(1,4):
            levels = [(*p,w) for p in levels for w in BOARD.neighbours[p[-1]] if depths[w]==n]
            paths.update(levels)
            after = set()
            for old in possible:
                for u,v in BOARD.seams:
                    mask = (1<<u)|(1<<v)
                    after.add(old|mask if old&mask else old)
            assert all(depths[v]<=n for mask in after for v in range(12) if mask&(1<<v))
            possible = after
    assert paths == {tuple(row["route"]) for row in DATA["paths"]}
    assert len(paths)==300


def test_calibration_on_joint_pair_and_every_forward_codeword():
    source_ray = sum(law.port_vectors()[0][[0,1]])
    source_ray /= np.linalg.norm(source_ray)
    h = np.zeros((6,6))
    h[:3,:3] = np.outer(source_ray,source_ray)
    edges = {}
    for (a,b),g,record in DATA["calibrations"]:
        joint = np.kron(h,h)
        ks = law.pair_kraus(law.seam_kraus((a,b),math.sqrt(2)))
        out = sum(k@joint@k.conj().T for k in ks).reshape(6,6,6,6)
        held = np.trace(out,axis1=0,axis2=2)
        yes = np.trace(h@held).real
        assert abs(record[0]-yes)<1e-12 and abs(g-(1-yes)/2)<1e-12
        # Strict nonalignment also follows algebraically from independent
        # sqrt(2) and Q(sqrt(5)) components of the active axis.
        assert g>.03
        edges[a,b] = (1-yes)/2
    for row in DATA["paths"]:
        path = row["route"]
        for bit in (0,1):
            expected = {}
            for codes in product(range(8),repeat=len(path)-1):
                likelihood = 1.
                index = 0
                fired = False
                for j,code in enumerate(codes):
                    aa,bb,ab = code//4, (code//2)%2, code%2
                    if j==0:
                        aa_plus = 2/3
                        cross_minus = .5 if bit else 1/3
                    else:
                        aa_plus = 1.
                        cross_minus = edges[path[j-1],path[j]] if fired else 0.
                    likelihood *= (aa_plus if aa else 1-aa_plus)*bb*(1-cross_minus if ab else cross_minus)
                    fired = not ab
                    index = 9*index+code
                    if not likelihood:
                        break
                if likelihood:
                    expected[index] = likelihood
            actual = dict(row["forward_nonzero_word_id_and_weight_by_bit"][bit])
            assert actual.keys()==expected.keys()
            assert max(abs(actual[i]-v) for i,v in expected.items())<2e-13


def test_cuts_reversals_extra_channels_and_counting_resolution():
    for panel in DATA["paths"]:
        depth = len(panel["route"])-1
        f = np.array(panel["forward_local_codes_by_bit"])
        assert np.max(abs(f.sum(axis=1)-1)) < 1e-12
        leak = np.max(abs(np.diff(panel["reversed_local_codes_by_bit"],axis=0)))
        assert leak < 1e-12 if depth>1 else leak>.1
        cuts = panel["cut_local_codes_common_to_both_bits_by_cut"]
        assert all(abs(sum(x)-1)<1e-12 for x in cuts)
        assert cuts[-1][8]==1
        if depth>1:
            assert all(x[7]==1 for x in cuts[:-1])
        p0,p1 = panel["activation_by_bit"]
        n = panel["bank_size_99_percent_family"]
        a = math.log1p((p1-p0)/(1-p1))
        threshold = math.ceil(n*a/(math.log(p1/p0)+a))
        # Actual tails at the precomputed likelihood-ratio threshold,
        # independent of the producer's analytic Chernoff upper bound.
        assert max(binom.sf(threshold-1,n,p0), binom.cdf(threshold-1,n,p1))<.01/600
    c = DATA["additional_communication_controls"]
    assert abs(c["broadcast_total_variation"]-1/6)<1e-13
    assert c["coordinator_local_sign_law_common_to_both_bits"]==[0,0,0,0,0,0,0,1]
    assert c["coordinator_address_total_variation"]==1
