"""Disclose the intermediate request, withholding its outcome and the final request during prediction."""

from collections import Counter
from functools import cache
from hashlib import sha256
import json
from math import fsum, log, sqrt
from multiprocessing import Pool
from pathlib import Path
from subprocess import run
import sys

import numpy as np

from . import kernel, law, paired, returns, trial
from .readout import signed
from ..janus.split_reader.turn import dot


def arm(root, pool, hand):
    return release(root, pool, hand, 49900000 + 2000*trial.HANDS.index(hand), 1536)


def release(root, pool, hand, first, count):
    selected = list(returns.panel(1))
    with kernel.install(root, hand, paired=True, use_return=True) as script:
        stream = run(["node", str(script), "1", str(first), str(count)],
                     check=True, stdout=-1).stdout.splitlines()
    digest = sha256()
    histogram = Counter()
    args = [(1, seed, hand) for seed in range(first, first+count)]
    for line, check in zip(stream, pool.imap(returns.independent, args), strict=True):
        observed = json.loads(line)
        if observed != check:
            raise ValueError(f"Different Collider settlement at {check[0]}")
        digest.update(line+b"\n")
        book = observed[2]
        for src, h in selected:
            p, v = signed(book[h][0]), signed(book[src][0])
            q = book[h][1][0]
            t = signed(book[h][2])
            histogram[p, v, q, t] += 1
    return dict(hand=hand, first=first, digest=digest.hexdigest(),
                rows=[[*key, n] for key, n in sorted(histogram.items())])


def transfer(p, x, h):
    return (x + (p@x)*p)/2 + h*paired.C*np.cross(x,p)


@cache
def alignment(i, j):
    """Align the ordered oblique pair to one of two fixed pairs by a proper turn."""
    v = 1 if dot(i, j) == dot(0, 1) else law.network.opp[1]

    def frame(p, w):
        axis, direction = law.V[[p, w]]
        e = (direction-dot(p,w)*axis)/law.S
        return np.stack((axis, e, np.cross(axis, e)))

    entries = law.V @ frame(i,j).T @ frame(0,v)
    image = (entries @ law.V.T).argmax(axis=1)
    if not np.allclose(law.V[image], entries, atol=1e-12):
        raise ValueError("The pair does not align by a chart rotation")
    return image.tolist()


def compact(data):
    histogram = Counter()
    unused = 0
    for i, j, k, t, n in data["rows"]:
        if abs(dot(i,j)) == 1:
            unused += n
            continue
        image = alignment(i,j)
        q = image[k]
        axis = min(q, law.network.opp[q])
        histogram[image[j],axis,image[t]] += n
    return dict(hand=data["hand"], first=data["first"], digest=data["digest"], unused=unused,
                rows=[[0,*key,n] for key,n in sorted(histogram.items())])


@cache
def prediction(i, j, k, hand):
    p, v, q = law.V[[i,j,k]]
    u = transfer(p, v, hand)
    change = transfer(p, q*(q@u)-u/3, hand)
    if np.linalg.norm(change) > 2/3+1e-14:
        raise ValueError("Invalid prediction")
    return change, (v-(p@v)*p)/law.S, np.cross(v,p)/law.S


def measure(data):
    h = data["hand"]
    terms = [[], [], [], [], []]
    counts = [0]*5
    b = .25+(h*paired.C)**2
    goals = [(1+2*b)*(1+4*b)/225 + (1+4*b*b)/675, 0, 0, law.S/10, h*law.S*paired.C/5]
    for i, j, k, t, n in data["rows"]:
        if abs(dot(i,j)) == 1:
            continue
        change, e, f = prediction(i,j,k,h)
        terms[0].append(n*(change@law.V[t]))
        counts[0] += n
        for axis, pos in ((i,1),(j,3)):
            if abs(dot(axis,k)) == 1:
                for index, direction in ((pos,e),(pos+1,f)):
                    terms[index].append(n*(direction@law.V[t]))
                    counts[index] += n
    for i, (items,n,goal) in enumerate(zip(terms,counts,goals,strict=True)):
        yield n, fsum(items)/n, goal, (2/3 if i == 0 else 1)*sqrt(2*log(600)/n)


def records():
    return [json.loads(line) for line in Path(__file__).with_name("settings.jsonl").read_text().splitlines()]


if __name__ == "__main__":
    if len(sys.argv) > 1:
        with Pool(6) as pool:
            for hand in trial.HANDS:
                print(json.dumps(compact(arm(sys.argv[1], pool, hand)), separators=(",", ":")), flush=True)
    else:
        for record in records():
            print(record["hand"], *measure(record))
