"""Reconstruct the live service on six explicit electric pointers."""

from collections import defaultdict

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from tools.strict_json import load
from model.candidate_laws.reciprocal_seam.electric import repair_terms, swap_term
from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_26.material_equivalence import live_repair as live


PERIOD = 3*29  # 174 lifted positions, exceeding the width of both order-40 polynomials.


def insert(key, j, term):
    stocks, flux = map(list, key)
    stocks[j], stocks[(j+1)%6], flux[j] = term.left, term.right, term.flux % PERIOD
    return tuple(stocks),tuple(flux)


def operator(seeds):
    states = list(dict.fromkeys(seeds))
    ids = {key:i for i,key in enumerate(states)}
    row, col, value = [], [], []
    loads = (0,1,1,1,1,1,2)
    for i, key in enumerate(states):
        stocks, flux = key
        energy = 0
        for j, a in enumerate(stocks):
            b = stocks[(j+1)%6]
            if a == b:
                continue
            moved = insert(key,j,swap_term(a,b,flux[j]))
            if moved not in ids:
                ids[moved] = len(states)
                states.append(moved)
            row.append(ids[moved])
            col.append(i)
            value.append(-0.5)
            energy += 8*(loads[a]-loads[b])**2 + 0.5
        row.append(i)
        col.append(i)
        value.append(energy)
    h = coo_matrix((value,(row,col)),shape=(len(states),len(states))).tocsr()
    assert (h.T != h).nnz == 0
    return states, ids, h


def explicit_flight(launch):
    stocks = [4]*6
    stocks[launch], stocks[0] = 6, 0
    key = tuple(stocks), (0,)*6
    states, _, h = operator([key])
    assert len(states) == 29*6*5
    start = np.zeros(len(states),complex)
    start[0] = 1
    pre = expm_multiply(-0.125j*h,start)
    quiet = pre.copy()
    branches = defaultdict(lambda:defaultdict(complex))
    for i,key in enumerate(states):
        stocks, flux = key
        for w in repair_terms(stocks[5],stocks[0],flux[5]):
            if w.collar is not None:
                quiet[i] = 0
                branches[w.collar][insert(key,5,w)] += float(w.amplitude)*pre[i]
    original = np.zeros(6)
    for (stocks, _), v in zip(states,expm_multiply(-0.125j*h,quiet), strict=True):
        original[stocks.index(6)] += abs(v)**2
    out, ids, ring = operator([key for branch in branches.values() for key in branch])
    assert len(out) == 29*6
    product = np.zeros(6)
    quadrature = np.zeros(2)
    for amps in branches.values():
        psi = np.zeros(len(out),complex)
        for key,v in amps.items():
            psi[ids[key]] = v
        final = expm_multiply(-0.125j*ring,psi)
        for i,key in enumerate(out):
            s,f = key
            product[s.index(5)] += abs(final[i])**2
            if s[5] == 5:
                k = ids[insert(key,5,swap_term(s[5],s[0],f[5]))]
                for j,vec in enumerate((psi,final)):
                    quadrature[j] += 2*(vec[i].conjugate()*vec[k]).real
    return dict(original_stock=np.append(original,product.sum()), converted_single=product,
                electric_charge=original+product, product_exchange_at_service_and_landing=quadrature)


def test_native_midflight_and_landing_on_a_finite_electric_cover():
    rows = load(live.RECEIPT)["records"]
    for launch in (4,5):
        native = next(r["live"] for r in rows if r["gain"] == "8" and r["tag"] == 6 and
                      r["launch"] == launch and r["vacancy_at_mouth"])
        for name,reference in explicit_flight(launch).items():
            lo,hi = np.array(native[name],float).T/1e12
            assert np.all(lo-2e-14 <= reference) and np.all(reference <= hi+2e-14)


def test_a_midflight_flux_readout_resolves_the_weak_alternatives():
    _, converted, marks = live.service({(5,0):(1,0)},6,5)
    assert len(marks) == 4 and len(converted) == 2
    for branch in converted.values():
        assert live.exchange_numerator(branch) == -2
        # A sharp intermediate flux reading resolves the two weak alternatives.
        assert sum(live.exchange_numerator({k:v}) for k,v in branch.items()) == 0


def test_all_arms_and_changed_gain():
    assert matches(live.RECEIPT,live.experiment())
