"""Single-cluster attenuation and every independent-fragment threshold on the cell."""
from itertools import combinations, product

import numpy as np


def momentum_columns(words, winding):
    dimers = len(words[0])
    index = {word: i for i, word in enumerate(words)}
    used = set()
    columns = []
    for word in words:
        if word in used:
            continue
        orbit = []
        while word not in used:
            used.add(word)
            orbit.append(index[word])
            word = word[-1:] + word[:-1]
        if (winding * len(orbit)) % dimers == 0:
            column = np.zeros(len(words), complex)
            column[orbit] = np.exp(2j * np.pi * winding * np.arange(len(orbit)) / dimers)
            columns.append(column / np.sqrt(len(orbit)))
    return np.column_stack(columns)


def spectrum(n, marks):
    locations = list(combinations(range(n), marks))
    index = {slots: i for i, slots in enumerate(locations)}
    dimer_words = [tuple(int(2*j in slots) + int(2*j + 1 in slots) for j in range(n//2))
                   for slots in locations]
    words = sorted(set(dimer_words))
    labels = {w: i for i, w in enumerate(words)}
    local = np.zeros((len(locations), len(words)))
    local[np.arange(len(locations)), [labels[w] for w in dimer_words]] = 1
    local /= np.linalg.norm(local, axis=0)
    # V embeds dimer-symmetric modes. V* P_odd V is the full-cycle transfer
    # in that basis since the final even matching is V V*.
    odd = local.copy()
    for a in range(1, n, 2):
        b = (a + 1) % n
        sites = list(range(n))
        sites[a], sites[b] = b, a
        permutation = [index[tuple(sorted(sites[i] for i in slots))] for slots in locations]
        odd = (odd + odd[permutation]) / 2
    transfer = local.T @ odd
    compact = []
    for slots in locations:
        gaps = [b - a for a, b in zip(slots, slots[1:] + (slots[0] + n,), strict=True)]
        compact.append(n - max(gaps) + 1 <= n // 2)
    rows = []
    for k in range(n // 2):
        spatial = momentum_columns(words, k)
        vals, modes = np.linalg.eigh(spatial.conj().T @ transfer @ spatial)
        leading = modes[:, abs(vals - vals[-1]) < 1e-11]
        ensemble = local @ spatial @ leading
        rows.append((float(vals[-1]), float(np.sum(abs(ensemble[compact])**2) / leading.shape[1])))
    return rows


def partitions(total, minimum=1):
    yield (total,)
    for first in range(minimum, total // 2 + 1):
        for tail in partitions(total - first, first):
            yield (first, *tail)


def comparison(n=12):
    spectra = {m: spectrum(n, m) for m in range(1, 5)}
    dimers = n // 2
    inventory = {}
    for m, modes in spectra.items():
        thresholds = {}
        for pieces in partitions(m):
            if len(pieces) < 2:
                continue
            best = np.zeros(dimers)
            for winds in product(range(dimers), repeat=len(pieces)):
                amplitude = np.prod([spectra[size][k][0] for size, k in zip(pieces, winds, strict=True)])
                total = sum(winds) % dimers
                best[total] = max(best[total], amplitude)
            thresholds["+".join(map(str, pieces))] = np.round(best, 12).tolist()
        inventory[str(m)] = {
            "largest_amplitudes_by_winding": [round(a, 12) for a, _ in modes],
            "probability_in_some_six_consecutive_sites_on_top_space": [round(p, 12) for _, p in modes],
            "largest_fragment_amplitudes_by_winding": thresholds,
        }
    return inventory
