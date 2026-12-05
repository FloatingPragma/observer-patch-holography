"""Independent native-edge reconstruction of the common material transfer."""

import json
from collections import deque
from fractions import Fraction as Q
from math import comb, factorial

import numpy as np
import pytest
from scipy.sparse import coo_matrix

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_26.material_equivalence import material
from model.candidate_laws.reciprocal_seam.openwave.row_26.material_equivalence import material_readings as read


def literal_moments(survey, tag, guard):
    """Keep tuple-valued electric pointers and explicit native permutation terms.

    An order-n expectation is a closed walk of length at most n+1 from the
    prepared support back to it. Its midpoint lies within floor((n+1)/2)
    swaps of that support. Radius three suffices through order six.
    """
    initial, _ = material.prepare(survey,tag,guard)
    ring = survey["exterior_ring"]
    edges = [tuple(e) for e in survey["source_bonds"]]
    edges += [tuple(sorted((a,b))) for a,b in zip(ring,ring[1:]+ring[:1],strict=True)]
    sites = ring+sorted({a for e in edges for a in e} - set(ring))
    pairs = [(sites.index(a),sites.index(b)) for a,b in edges]
    def unpack(key):
        vacancy, charged, encoded = key
        stocks = tuple(0 if vacancy & 1<<j else 5 if charged & 1<<j else 4 for j in range(len(sites)))
        flux = tuple(3*(encoded//(32**j)%32-16) for j in range(len(pairs)))
        return stocks,flux

    def swap(key,e):
        stocks,flux = key
        a,b = pairs[e]
        term = swap_term(stocks[a],stocks[b],flux[e])
        values = list(stocks)
        values[a], values[b] = term.left, term.right
        pointers = list(flux)
        pointers[e] = term.flux
        return tuple(values), tuple(pointers)

    starts = {unpack(k):v for k,v in initial.items()}
    ids = {w:i for i,w in enumerate(starts)}
    queue = deque((w,0) for w in starts)
    while queue:
        key, distance = queue.popleft()
        if distance == 3:
            continue
        for e in range(len(edges)):
            other = swap(key,e)
            if other not in ids:
                ids[other] = len(ids)
                queue.append((other,distance+1))

    row, col, val = [],[],[]
    mouth_from, mouth_to, strict_from, strict_to = [],[],[],[]
    population = np.zeros(len(ids),dtype=np.int64)
    for key,i in ids.items():
        stocks,_ = key
        population[i] = stocks[1] == tag
        diagonal = 0
        for e,(a,b) in enumerate(pairs):
            moved = swap(key,e)
            diagonal += 2*read.KAPPA*(material.load(stocks[a])-material.load(stocks[b]))**2+1
            k = ids.get(moved)
            if k is None:
                continue
            row.append(k); col.append(i); val.append(-1)
            if e == 12 and stocks[0] == tag and stocks[1] != tag:
                mouth_from.append(i); mouth_to.append(k)
                if stocks[1:6] == (4-tag,)*5:
                    strict_from.append(i); strict_to.append(k)
        row.append(i); col.append(i); val.append(diagonal)
    gen = coo_matrix((val,(row,col)),shape=(len(ids),len(ids)),dtype=np.int64).tocsr()
    assert (gen != gen.T).nnz == 0
    # ||2H|| <= 18*(2*8+2); the initial vector has squared norm eight.
    assert 8*324**6 < np.iinfo(np.int64).max
    v = np.zeros(len(ids),dtype=np.int64)
    for key,i in starts.items():
        v[ids[key]] = i
    vectors = [v]
    for _ in range(6):
        vectors.append(gen @ vectors[-1])
    out = []
    for n in range(7):
        moments = np.zeros(3,dtype=np.int64)
        for j in range(n+1):
            k = n-j
            a,b = vectors[j],vectors[k]
            angle = (j-k)%4
            if angle%2:
                for idx,(left,right) in enumerate(((strict_from,strict_to),(mouth_from,mouth_to))):
                    moments[idx] += (1 if angle == 1 else -1)*comb(n,j)*2*(a[left] @ b[right])
            else:
                moments[2] += (1 if angle == 0 else -1)*comb(n,j)*(a @ (population*b))
        out.append([Q(int(x),8*2**n*factorial(n)) for x in moments])
    return list(zip(*out,strict=True))


def test_full_generator_against_literal_native_walks():
    survey = json.loads(material.SURVEY.read_bytes())
    report = json.loads(read.RECEIPT.read_bytes())
    for arm in report["arms"]:
        strict, current, local = literal_moments(survey, arm["tag"], arm["guard"])
        assert list(strict[:6]) == list(map(Q,arm["signed_one_tag_coefficients"]))
        assert list(current) == list(map(Q,arm["all_sector_current_coefficients"]))
        assert list(local) == list(map(Q,arm["local_stock_coefficients"][1]))


def test_complete_release_and_hand_deposit():
    assert matches(read.RECEIPT,read.report())


@pytest.mark.parametrize("change", ("owner_order", "missing_station", "reverse_ring", "reverse_bond", "kernel"))
def test_source_booking_rejects_substitutions(change):
    survey = json.loads(material.SURVEY.read_bytes())
    if change == "owner_order":
        survey["source_owners"].reverse()
    elif change == "missing_station":
        survey["exterior_ring"][4] = 987654321
    elif change == "reverse_ring":
        ring = survey["exterior_ring"]
        ring[1:] = reversed(ring[1:])
    elif change == "reverse_bond":
        survey["source_bonds"][0].reverse()
    else:
        survey["native_primary_kernel_sha256"] = "0"*64
    with pytest.raises(ValueError, match="booking differs"):
        material.prepare(survey,0,4)


def test_neutral_guard_cannot_be_replaced_by_a_charged_single_of_equal_load():
    with pytest.raises(ValueError, match="neutral recoil preparation"):
        material.prepare(json.loads(material.SURVEY.read_bytes()),0,5)


def test_hand_decodes_the_observed_count_across_its_calibrated_branch():
    for exposure in (Q(0), Q(1, 32), Q(3, 32), Q(1, 8)):
        lower, upper = read.hand_probability(exposure)
        count = round(read.HAND_SHOTS*(lower+upper)/2)
        start, end = read.decode_hand(count)
        assert start <= exposure*read.SCALE <= end
        assert not start <= read.TIME*read.SCALE <= end
    with pytest.raises(ValueError, match="inconsistent"):
        read.decode_hand(3*read.HAND_SHOTS//4)
