"""Local binary correlation tests for the three Cartesian settings at each end."""

from itertools import combinations, product
from math import fsum

import numpy as np


def _rectangles():
    witnesses = []
    for own in combinations(range(3), 2):
        for held in combinations(range(3), 2):
            for signs in product((-1, 1), repeat=4):
                if signs.count(-1) % 2:
                    matrix = np.zeros((3, 3), dtype=np.int8)
                    matrix[np.ix_(own, held)] = np.reshape(signs, (2, 2))
                    witnesses.append(matrix)
    return np.array(witnesses)


CHSH_SIGNS = _rectangles()
CHSH_SIGNS.setflags(write=False)
TIE_TOLERANCE = 1e-12


def _scores(correlations):
    tables = np.asarray(correlations)
    if tables.shape[-2:] != (3, 3) or tables.dtype.kind not in "ifu":
        raise ValueError("expected real 3 by 3 correlation tables")
    tables = tables.astype(float, copy=False)
    if not np.all(np.isfinite(tables)) or np.any(np.abs(tables) > 1 + TIE_TOLERANCE):
        raise ValueError("correlations must be finite expectations of binary products")
    return np.einsum("...ij,kij->...k", tables, CHSH_SIGNS)


def select_witness(correlations):
    """Choose one oriented CHSH game per table, breaking numerical ties in menu order.

    The returned score belongs to the chosen game. Matrix indices are ordered
    (transported axis, held axis). Leading axes label the separate experiments.
    """
    scores = _scores(correlations)
    maxima = scores.max(axis=-1, keepdims=True)
    indices = (scores >= maxima - TIE_TOLERANCE).argmax(axis=-1)
    values = np.take_along_axis(scores, indices[..., None], axis=-1)[..., 0]
    return indices, values


def local_visibility(correlations):
    """Largest v in [0,1] for which independent fair noise gives local correlations v C."""
    maxima = _scores(correlations).max(axis=-1)
    return 2 / np.maximum(2, maxima)


def game_signs(indices, own, held):
    """Return the scored product (+1 or -1), or zero for an unscored setting."""
    for positions, size in ((indices, len(CHSH_SIGNS)), (own, 3), (held, 3)):
        values = np.asarray(positions)
        if values.dtype.kind not in "iu" or np.any(values < 0) or np.any(values >= size):
            raise ValueError("invalid CHSH game or axis")
    return CHSH_SIGNS[indices, own, held]


def log_e_value(wins, losses, alternative=0.8):
    """Fixed-bet log e-value for conditional local win probability at most 3/4.

    Counts refer to one arm's eligible rectangular settings. Off-menu settings
    and gates decided before settings contribute a factor of one. Products of
    these factors are valid under the conditional null even at a stopping time.
    """
    wins, losses, alternative = map(np.asarray, (wins, losses, alternative))
    for count in (wins, losses):
        if count.dtype.kind not in "iu" or np.any(count < 0):
            raise ValueError("game counts must be nonnegative integers")
    if wins.shape != losses.shape or alternative.shape not in ((), wins.shape):
        raise ValueError("wins, losses and stratum-specific bets must match")
    if alternative.dtype.kind not in "ifu" or not np.all((0.75 <= alternative) & (alternative <= 1)):
        raise ValueError("expected a win-probability bet in [3/4, 1]")
    excess = np.broadcast_to(alternative.astype(float) - 0.75, wins.shape)
    if np.any((excess == 0.25) & (losses > 0)):
        return float("-inf")
    loss = losses > 0
    win_terms = wins * np.log1p(excess / 0.75)
    loss_terms = losses[loss] * np.log1p(-excess[loss] / 0.25)
    return fsum(win_terms.flat) + fsum(loss_terms.flat)


def stratified_log_e_value(wins, losses, scores):
    """Bet the source game forecast 1/2 + S/8; a forecast below 3/4 abstains."""
    scores = np.asarray(scores)
    if scores.shape != np.shape(wins) or scores.dtype.kind not in "ifu":
        raise ValueError("one real source score is required for each stratum")
    if not np.all(np.isfinite(scores)) or np.any(scores < -4-TIE_TOLERANCE) or np.any(scores > 4+TIE_TOLERANCE):
        raise ValueError("a binary CHSH sum has magnitude at most four")
    return log_e_value(wins, losses, np.clip(0.5 + scores.astype(float) / 8, 0.75, 1))
