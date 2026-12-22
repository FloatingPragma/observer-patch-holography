"""Connected translation blocks of the native ternary exchange on a ring."""

import numpy as np
from numba import njit, types
from numba.typed import Dict
from scipy.sparse import coo_matrix


PAIR = types.UniTuple(types.uint64, 2)


@njit(cache=True)
def rot_right(mask, shift, n, all_bits):
    return (mask >> shift) | ((mask << (n - shift)) & all_bits)


@njit(cache=True)
def representative(vacant, excess, n, all_bits):
    best_vacant, best_excess, shift = all_bits, all_bits, 0
    # The smallest rotation must have a vacancy in the low bit. Otherwise
    # shifting one place without wrap would strictly decrease its mask.
    for i in range(n):
        if not ((vacant >> i) & 1):
            continue
        shifted = rot_right(vacant, i, n, all_bits)
        if shifted < best_vacant:
            best_vacant, best_excess, shift = shifted, rot_right(excess, i, n, all_bits), i
        elif shifted == best_vacant:
            other = rot_right(excess, i, n, all_bits)
            if other < best_excess:
                best_excess, shift = other, i
    return best_vacant, best_excess, shift


@njit(cache=True)
def changed(vacant, excess, site, n):
    a, b = np.uint64(1) << site, np.uint64(1) << ((site + 1) % n)
    av, bv = bool(vacant & a), bool(vacant & b)
    ae, be = bool(excess & a), bool(excess & b)
    if av == bv and ae == be:
        return vacant, excess, 0
    toggles = a | b
    vv = vacant ^ toggles if av != bv else vacant
    ee = excess ^ toggles if ae != be else excess
    difference = int(ae) - int(av) - int(be) + int(bv)
    return vv, ee, difference * difference


@njit(cache=True)
def decompose(n, defects, capacity, depth):
    all_bits = (np.uint64(1) << n) - np.uint64(1)
    vacant, excess = np.uint64(0), np.uint64(0)
    for i in range(defects):
        if i % 2:
            excess |= np.uint64(1) << i
        else:
            vacant |= np.uint64(1) << i
    vacant, excess, _ = representative(vacant, excess, n, all_bits)
    masks = np.empty((capacity, 2), dtype=np.uint64)
    masks[0] = vacant, excess
    index = Dict.empty(key_type=PAIR, value_type=types.int32)
    index[vacant, excess] = np.int32(0)
    filled, start, stop = 1, 0, 1
    ends = np.empty(depth + 2, dtype=np.int32)
    ends[0] = 1
    for layer in range(1, depth + 2):
        for item in range(start, stop):
            v, e = masks[item]
            for site in range(n):
                vv, ee, cost = changed(v, e, site, n)
                if cost == 0:
                    continue
                a, b, _ = representative(vv, ee, n, all_bits)
                if (a, b) in index:
                    continue
                if filled == capacity:
                    return masks[:stop], ends[:layer], False
                masks[filled] = a, b
                index[a, b] = np.int32(filled)
                filled += 1
        ends[layer] = filled
        if filled == stop:
            return masks[:filled], ends[:layer + 1], True
        start, stop = stop, filled
    return masks[:filled], ends, False


@njit(cache=True)
def columns(masks, size, n, defects):
    all_bits = (np.uint64(1) << n) - np.uint64(1)
    index = Dict.empty(key_type=PAIR, value_type=types.int32)
    for i, (v, e) in enumerate(masks):
        index[v, e] = np.int32(i)
    rows = np.empty(size * 2 * defects, dtype=np.int32)
    cols = np.empty_like(rows)
    shifts = np.empty(len(rows), dtype=np.uint8)
    terms = np.zeros((size, 2), dtype=np.int16)
    moment = np.zeros(size, dtype=np.int16)
    vacancies = np.empty((size, (defects + 1) // 2), dtype=np.uint8)
    filled = 0
    for j in range(size):
        v, e = masks[j]
        vacancy_count = 0
        for site in range(n):
            if (v >> site) & 1:
                moment[j] -= site
                vacancies[j, vacancy_count] = site
                vacancy_count += 1
            elif (e >> site) & 1:
                moment[j] += site
            vv, ee, cost = changed(v, e, site, n)
            if cost == 0:
                continue
            a, b, shift = representative(vv, ee, n, all_bits)
            rows[filled] = index[a, b]
            cols[filled] = j
            shifts[filled] = shift
            filled += 1
            terms[j, 0] += cost
            terms[j, 1] += 1
        assert vacancy_count == vacancies.shape[1]
    return rows[:filled], cols[:filled], shifts[:filled], terms, moment, vacancies


def operator(graph, available, n, mode, strength, center):
    rows, cols, shift, terms, _, _ = graph
    size = len(terms)
    phase = np.exp(-2j * np.pi * mode * np.arange(n) / n)
    diagonal = strength * terms[:, 0] + terms[:, 1] / 2 - center
    ids = np.arange(size, dtype=np.int32)
    return coo_matrix(
        (np.r_[-0.5 * phase[shift], diagonal], (np.r_[rows, ids], np.r_[cols, ids])),
        shape=(available, size),
    ).tocsr()
