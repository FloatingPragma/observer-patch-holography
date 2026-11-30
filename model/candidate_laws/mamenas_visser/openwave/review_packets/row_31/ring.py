"""Physical cycle order, symmetric colour words and the two live matchings."""
from itertools import combinations


def ring(path):
    if len(set(path)) != len(path) or len(path) % 2:
        raise ValueError("the two matchings require a simple even cycle")
    n = len(path)
    words = list(combinations(range(n), 2))
    index = {w: j for j, w in enumerate(words)}
    permutations = []
    for parity in (1, 0):
        for a in range(parity, n, 2):
            b = (a + 1) % n
            sites = list(range(n))
            sites[a], sites[b] = b, a
            permutations.append([index[tuple(sorted((sites[r], sites[s])))] for r, s in words])
    return words, permutations


def gap(word, n):
    delta = abs(word[0] // 2 - word[1] // 2)
    return min(delta, n // 2 - delta)
