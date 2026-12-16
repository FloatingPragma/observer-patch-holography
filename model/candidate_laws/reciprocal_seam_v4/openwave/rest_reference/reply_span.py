"""When can one Level 202 home predict every later binary reply?"""

from functools import cache
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import branch_ratio as source
from ... import dynamics

OUT = Path(__file__).with_suffix(".json")
IDENTITY = np.eye(3)
YES = IDENTITY[[2]].T @ IDENTITY[[2]]
NO = IDENTITY - YES
TIMES = ((2,), (1, 2, 3), (0, 1, 2, 3))
SUFFIXES = ("", "wwy", "wy", "wny", "wnny", "y", "ny", "nny", "nnny")
PREFIXES = ("", "ww", "www", "w", "wnn", "wn", "nwn", "wwn", "nw")


def guide(field):
    path, base, _ = source.source(field)
    sites = path[2:5]
    edges = list(zip(sites, sites[1:]))
    order = [base.edges.index(e) for e in edges]
    assert order[0] < order[1]
    # Restrict three Gauss-checked registrations with the same frozen exterior.
    rows = [
        base.fluxes[base.words.index(tuple(5 if t == i else 0 for t in base.owners))]
        for i in sites
    ]
    assert all(len({x[j] for x in rows}) == 1 for j in range(7) if j not in order)
    s = dynamics.Sector(
        edges,
        dict.fromkeys(sites, 0) | {sites[0]: 5},
        [rows[0][j] for j in order],
    )
    ix = [s.words.index(tuple(5 if t == i else 0 for t in s.owners)) for i in sites]
    for index, row in zip(ix, rows, strict=True):
        assert tuple(s.fluxes[index]) == tuple(row[j] for j in order)
    return sites, [expm(-1j * s._generator(a))[np.ix_(ix, ix)] for a in s.layers]


def launches(F):
    z = F[2, 2] - np.trace(F) / 3
    h = F * (1j * z.conjugate() / abs(z))
    x = (h + h.conj().T) / 2
    x -= np.trace(x) * IDENTITY / 3
    return IDENTITY / 3 + x / 2, IDENTITY / 3 - x / 2


def history(F, initial, times):
    """Unconditional first-hit probabilities, including the last all-miss event."""
    t = 0
    v = initial
    answers = []
    for n in times:
        u = np.linalg.matrix_power(F, n - t)
        v = u @ v @ u.conj().T
        answers.append(v[2, 2].real)
        v = NO @ v @ NO
        t = n
    return answers + [np.trace(v).real]


def likelihood(F):
    # Each letter advances a sweep. The home either waits or reads one outcome.
    gates = {"w": F, "y": YES @ F, "n": NO @ F}

    @cache
    def ray(word):
        return gates[word[-1]] @ ray(word[:-1]) if word else IDENTITY[:, 2]

    def measure(word):
        return np.vdot(ray(word), ray(word)).real

    return measure


def blocks(F):
    prob = likelihood(F)
    return {
        a: np.array([[prob(u + a + v) for v in SUFFIXES] for u in PREFIXES])
        for a in ("", "w", "y", "n")
    }


def predict(tables, word):
    h = tables[""]
    row = h[0]
    for letter in word:
        row = np.linalg.solve(h.T, row) @ tables[letter]
    return row[0]


def panel(field):
    sites, (a, b) = guide(field)
    F = b @ a
    cases = []
    for rho in launches(F):
        cases.append(
            dict(
                single=[history(F, rho, (j,))[0] for j in range(4)],
                adjacent=history(F, rho, (0, 1)),
                skip=history(F, rho, (0, 2)),
                records=[history(F, rho, t) for t in TIMES],
            )
        )
    tables = blocks(F)
    prob = likelihood(F)
    held = {
        word: dict(predicted=predict(tables, word), observed=prob(word))
        for word in ("nwwwnwnwy", "wwnwwwywnwyn", "wwwwwnnwwwnnnwy")
    }
    return dict(
        field=field,
        sites=sites,
        cases=cases,
        blocks={k: v.tolist() for k, v in tables.items()},
        held=held,
    )


def report():
    return dict(manifest=source.sg.PIN, panels=[panel(f) for f in (-1, 0)])


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
