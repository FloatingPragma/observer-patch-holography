"""Directional order from the monitored v4 returns without staging exchanges."""

import argparse
import json
from itertools import product
from math import log

import numpy as np

from . import detector as d, read
from ...row_28 import local_gain as local

LAST = "7070700070"


def histories(horizon):
    """Every nonempty concatenation of local records 0 and 70 through horizon."""
    words = [""]
    for _ in range(horizon):
        words = [w+b for w, b in product(words, ("0", "70")) if len(w+b) <= horizon]
        yield from words


def axis(word):
    """Integer pullback of the terminal 02 question, independent of the fields."""
    x, y, z = 0, 0, 4**len(word)
    while word:
        if word.endswith("70"):
            x, y, z = (3*x+z-2*y)//4, (x-z)//2, (3*x+z+6*y)//4
            word = word[:-2]
        elif word.endswith("0"):
            word = word[:-1]
        else:
            raise ValueError("Unrecognized return")
        x, y = y, -x
    return x, y, z


def settings():
    r = d.ranges
    u = np.sqrt([3, 3, 1])*axis(LAST)/4**len(LAST)
    centre = np.eye(2)/4
    other = centre+.2*np.einsum("i,ijk->jk", [.91, *(-u)], r.PAULI)
    return [r.Q @ k @ r.Q.T+(1-np.trace(k))*r.pure(r.S) for k in (centre, other)]


def events(field, words):
    """Propagate each recorded branch. Only homes 0,2,3 are monitored."""
    s, (a, b), lower, basis = d.apparatus(field)
    labels = lower[:, local.SITES] @ [4, 2, 1]
    sweep = b @ a
    matches, odds = [], []
    for word in words:
        x = basis
        for symbol in word:
            x = (labels == int(symbol))[:, None]*(sweep @ x)
        odd = (x-x[s.swaps[0]])/2
        matches.append(x.conj().T @ x)
        odds.append(odd.conj().T @ odd)
    return np.array(matches), np.array(odds)


def counts(field, words):
    rng = np.random.default_rng([d.SEED, abs(field), 4])
    match, odd = [np.einsum("wij,kji->kw", effect, settings()).real
                  for effect in events(field, words)]
    # A fresh bank per word. Retain all three totals, including unmatched copies.
    n = rng.binomial(d.DRAWS, match)
    yes = rng.binomial(n, odd/match)
    return np.stack([d.DRAWS-n, n-yes, yes], axis=-1)


def compare(records):
    """Use only the unmatched, matching even and matching odd counts."""
    if records.dtype.kind not in "iu" or np.any(records < 0) or np.any(records > d.DRAWS):
        raise ValueError("Invalid counts")
    if not np.all(records.sum(axis=-1) == d.DRAWS):
        raise ValueError("Missing trials")
    n = records[:, :, 1:].sum(axis=-1)
    if n.min() == 0:
        raise ValueError("Unresolved history")
    y = records[:, :, 2]/n
    err = np.sqrt(log(2*read.BUDGET/.01)/(2*n))+1e-10
    delta = y[1]-y[0]
    radius = err.sum(axis=0)
    return dict(minimum_matches=int(n.min()), short_lower=min((delta-radius)[:-1]),
                longer_upper=delta[-1]+radius[-1], words=len(delta))


def replay():
    words = [*histories(9), LAST]
    reports, tables = [], []
    for field in (0, -1):
        table = counts(field, words)
        reports.append(dict(field=field, **compare(table)))
        tables.append(dict(field=field, words=words, records=table))
    return reports, tables


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    reports, data = replay()
    print(json.dumps(dict(summary=reports, records=data) if args.raw else reports,
                     default=lambda x: x.tolist(), indent=2))
