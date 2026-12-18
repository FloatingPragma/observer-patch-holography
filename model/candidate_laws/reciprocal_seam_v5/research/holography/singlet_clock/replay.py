"""Replay all five sharp ensembles and project the Collider release without naming a hidden colour."""

import json
import os
from pathlib import Path
import subprocess
from types import SimpleNamespace

import numpy as np
from scipy.sparse import csr_matrix, diags, eye, kron

from ....base import calendar
from ....openwave.row_13 import embedding
from . import charge as c
from . import contrast

HERE = Path(__file__).parent
VERSION = "bdc6d678ede93b2f9f143dc8f764bf515510fa3f"
UNIT = 10**14
STOPS = (1, 2, 3, 4, 8)
RATE = 10**9


def collider(*, neutral=False, vacancy=False):
    root = os.environ.get("OPH_LDC_ROOT", HERE.parents[6] / "large-defect-collider")
    args = ["node", HERE / "collider.mjs", root]
    if vacancy:
        args.append("vacancy")
    elif neutral:
        args.append("neutral")
    data = json.loads(subprocess.check_output(args))
    assert data["charges"] == [0, 1, 1, 1, 0, -3, -3]
    table = [[f, a, b, *(round(x*UNIT) for x in z)] for f, a, b, *z in data["table"]]
    return dict(commit=VERSION, unit=UNIT, charges=data["charges"], table=table)


def stored():
    return json.loads((HERE / "collider.json").read_bytes())


def columns(data):
    out = np.zeros((19, 6, 6, 2), complex)
    assert data["unit"] == UNIT and data["commit"] == VERSION
    for f, a, b, u, v, x, y in data["table"]:
        out[f+9, a, b] = [complex(u, v)/UNIT, complex(x, y)/UNIT]
    norms = (abs(out[:, [1, 2, 3, 5]][:, :, [1, 2, 3, 5]])**2).sum(axis=-1)
    np.testing.assert_allclose(norms, 1, rtol=0, atol=3e-14)
    return out


def words(shape):
    names = contrast.words(shape)
    stock = np.zeros((len(c.LAYOUTS), len(names), 9), dtype=int)
    for i, mask in enumerate(c.LOWER):
        stock[i][:, mask] = 5
        stock[i][:, ~mask] = np.asarray(names)
    return stock.reshape(-1, 9)


def sharp_layers(data, offset, stock, groups=c.LIST):
    """Keep all colours, including distinct placements at the same three negative sites."""
    turns = columns(data)
    cuts = np.cumsum(np.asarray(data["charges"])[stock], axis=1)
    assert np.all(cuts[:, -1] == -3)
    digits = 6**np.arange(8, -1, -1)
    codes = stock @ digits
    order = np.argsort(codes)
    assert np.all(np.diff(codes[order]) > 0)
    rows = np.arange(len(stock))
    for group in groups:
        hold = np.ones(len(stock), complex)
        for k in set(range(8)).difference(group):
            # Two identical names on this link give just the electric phase.
            hold *= turns[cuts[:, k]+offset+9, 1, 1, 0]
        u = diags(hold, format="csr")
        for k in group:
            a, b = stock[:, k:k+2].T
            swapped = codes + (b-a)*(digits[k]-digits[k+1])
            target = order[np.searchsorted(codes[order], swapped)]
            assert np.array_equal(codes[target], swapped)
            assert np.array_equal(cuts[target, k]-cuts[:, k],
                                  np.asarray(data["charges"])[b]-np.asarray(data["charges"])[a])
            stay, move = turns[cuts[:, k]+offset+9, a, b].T
            turn = diags(stay) + csr_matrix((move, (target, rows)), shape=u.shape)
            u = turn @ u
        yield u


def frame():
    signs, det = calendar.projection()
    return embedding.colour_frame(SimpleNamespace(signs=signs, det=det))


def compressed(data, offset, groups=c.LIST):
    """Retain the five determinant columns in every balanced layout for long delays."""
    lift = kron(eye(84), csr_matrix(frame()), format="csr")
    for layer in sharp_layers(data, offset, words((2, 2, 2)), groups):
        out = layer @ lift
        reduced = lift.T @ out
        # The full map on sharp names must not lose weight to other colour sectors.
        assert np.linalg.norm((out-lift @ reduced).data) < 1e-11
        yield reduced


def track(gates, launch, size):
    """Joint layout probabilities from a uniform mixture, with all failures included."""
    initial = c.LAYOUTS.index(launch)
    columns = np.zeros((84, size, size), complex)
    columns[initial] = np.eye(size)
    state = columns.reshape(84*size, size)
    rates = []
    for n in range(1, max(STOPS)+1):
        for gate in gates:
            state = gate @ state
        if n in STOPS:
            p = (abs(state)**2).reshape(84, size, size).sum(axis=(1, 2))/size
            assert abs(p.sum()-1) < 2e-11
            rates.append(p)
    return np.array(rates)


def banks(data, offset):
    answer = []
    for shape in contrast.PATTERNS:
        stock = words(shape)
        gates = list(sharp_layers(data, offset, stock))
        answer.append(track(gates, c.LAUNCH[offset], len(stock)//84))
    return np.array(answer)


def rates(p):
    return np.rint(p*RATE).astype(int).tolist()


def reading(data):
    setting = c.registration()
    trials = []
    for offset, launch in enumerate(c.LAUNCH):
        raw = banks(data, offset)
        inferred = np.einsum("i,ist->st", contrast.weights(), raw)/5
        direct = track([g for _, g in c.layers(offset)], launch, 5)
        np.testing.assert_allclose(inferred, direct, atol=1e-10, rtol=0)
        trials.append(dict(offset=offset, launch=list(launch), lower=rates(raw @ c.LOWER),
                           singlet=rates(direct @ c.LOWER)))
    return dict(**setting, collider=data["commit"], sweeps=list(STOPS), unit=RATE,
                patterns=list(map(list, contrast.PATTERNS)), trials=trials)


if __name__ == "__main__":
    data = collider()
    result = reading(data)
    for name, result in (("collider", data), ("replay", result)):
        (HERE / f"{name}.json").write_text(json.dumps(result, separators=(",", ":"))+"\n",
                                           encoding="utf-8")
