"""Register the two lines and check the Collider against the full joint release."""

from functools import cache
from itertools import pairwise
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.linalg import expm

from .. import velocity as v
from ...returns import survey

HERE = Path(__file__).parent
OBSERVERS = survey.stream.PANEL
PIN = "bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593"
MANIFEST = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"


def relative(delays, omit):
    """The training panel has access only to relative receipts in its six journals."""
    train = np.delete(delays, omit, axis=1)
    distances = train-train[:1]
    if not np.all(distances == distances[:, :1]):
        raise ValueError("The six rulers disagree")
    return distances[:, 0]


@cache
def register():
    data = survey.read()
    rows = np.array(data["receipts"])
    assert rows.shape == (12, 7) and survey.stream.PIN == MANIFEST
    held = {}
    for i, observer in enumerate(OBSERVERS):
        delta = relative(rows, i)
        np.testing.assert_array_equal(delta, rows[:, i]-rows[0, i])
        np.testing.assert_array_equal(delta, np.arange(12))
        held[str(observer)] = int(rows[0, i])
    g, rank = v.sphere(4)
    long = v.longest_line(g)
    line = dict(homes=list(map(int, long)), ranks=[rank[frozenset(e)] for e in pairwise(long)])
    ref = json.loads((v.HERE / "readings.json").read_bytes())["reading"]["line"]
    assert line["homes"] == ref["homes"] and line["ranks"] == ref["sealed_ranks"]
    assert v.spheres.PINS["levels"]["4"]["archive"] == PIN
    return dict(world=dict(homes=data["line"], ranks=data["visits"], bases=held,
                           manifest=MANIFEST, extract=survey.PIN),
                sphere=dict(**line, archive=PIN))


def job(name, n, stock="balanced", order="sealed"):
    ranks = register()[name]["ranks"][:n-1]
    if len(ranks) != n-1 or n < 3:
        raise ValueError("Check the enrolled line length")
    if order == "opposite":
        ranks = ranks[::-1]
    elif order == "regular":
        ranks = [i % 2 for i in range(n-1)]
    elif order != "sealed":
        raise ValueError("Unknown order")
    tag, background, fields = {
        "balanced": (5, 1, [-2]),
        "other": (5, 3, [-2]),
        "neutral": (4, 0, [0]),
        "empty": (5, 0, [0]),
        "alternating": (5, 0, [-1, -2]),
        "tilted": (5, 1, [-1]),
    }[stock]
    return dict(tag=tag, background=background, initial=(fields*n)[:n-1],
                order=sorted(range(n-1), key=ranks.__getitem__))


def runs():
    for name, sizes in (("world", [12]), ("sphere", [12, 24, 48, 96])):
        for n in sizes:
            key = name+str(n)
            yield key, job(name, n)
            if name == "world" or n == 96:
                for stock in ("neutral", "other", "empty", "alternating", "tilted"):
                    yield key+"_"+stock, job(name, n, stock)
                for order in ("opposite", "regular"):
                    yield key+"_"+order, job(name, n, order=order)


def sector(entry):
    seq = entry["order"]
    n = len(seq)+1
    return v.dynamics.Sector([(k, k+1) for k in seq],
                             {j: entry["background"] if j else entry["tag"] for j in range(n)},
                             [entry["initial"][k] for k in seq])


def oph(entry):
    reg = sector(entry)
    where = np.argsort([w.index(entry["tag"]) for w in reg.words])
    assert len(where) == len(reg.owners)
    return np.array([expm(-1j*reg._generator(g)[np.ix_(where, where)]) for g in reg.layers])


def run(root, jobs):
    raw = subprocess.run(["node", str(HERE / "line.mjs"), str(root)], input=json.dumps(jobs),
                         check=True, text=True, stdout=subprocess.PIPE)
    return json.loads(raw.stdout)


def collider(root, jobs):
    for result in run(root, jobs):
        n = len(result[0])
        u = np.zeros((len(result), n, n), complex)
        for t, group in enumerate(result):
            for i, col in enumerate(group):
                for j, a, b in col:
                    u[t, j, i] = a+1j*b
        yield u


def releases(root=None):
    names, jobs = zip(*runs(), strict=True)
    stream = collider(root, jobs) if root is not None else (None for _ in jobs)
    for key, entry, u in zip(names, jobs, stream, strict=True):
        expected = oph(entry)
        if u is None:
            u = expected
        else:
            np.testing.assert_allclose(u, expected, rtol=0, atol=3e-14)
        result = np.eye(len(u[0]), dtype=complex)
        for step in u:
            result = step @ result
        yield key, len(u), result
