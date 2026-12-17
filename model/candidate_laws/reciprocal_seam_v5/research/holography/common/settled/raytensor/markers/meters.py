"""Measure the same interval by exchange signs, a charged spectator and a coherent pilot."""

import argparse
import json
from math import acos, atan2, pi
from pathlib import Path

import numpy as np

from . import apparatus as a, release as r, reader
from ..clockpath import probe

SEED = 202612171818
SIGN = 2**42
TIME = 2**46
NAMES = ("blank", "sum", "difference", "pilot", "other")
PATHS = {"report": r.BANKS, "one": r.FREE}
OUTPUT = a.HERE / "meters.json"


def helper(i, j):
    return a.visit(i, 8) + a.visit(i, j) + a.visit(i, 9) + a.visit(i, 8)


def setup():
    reg = probe.registration()
    assert reg["manifest"] == a.registration()["manifest"]
    assert reg["homes_DBACXZUTHY"][:8] == a.registration()["homes"][:8]
    assert reg["homes_DBACXZUTHY"][8:] == [1600534556, 1600534559]
    assert reg["fields"][-2:] == [-2, 0]
    return dict(edges=a.EDGES, plans={k: a.launch(k) for k in NAMES},
                meters=dict(paths=PATHS, tests=[helper(i, j) for i, j in a.EDGES[:7]]))


def fringe():
    # The source gate commutes with the H,Y part. Drop its common diagonal phase.
    splitter = probe.pulse_pair()
    x = splitter[:, 0]
    rates = dict(pulse=abs(x[1])**2, zero=abs((splitter @ x)[1])**2,
                 copied=float(abs(splitter[1])**2 @ abs(x)**2))
    for label, layers in PATHS.items():
        rates[label] = abs((splitter @ (x*np.exp(-1j*len(layers)*np.array([4, 5])/108)))[1])**2
    return rates


def predictions():
    data = {}
    clock = fringe()
    for name in NAMES:
        x = a.prediction(name)
        p = float(np.vdot(x, x).real)
        odd = {}
        for tag, layers in PATHS.items():
            z = x
            hits = []
            for group in layers:
                for k in group:
                    # Odd projector inferred independently from the v5 generator.
                    projector = (r.matching(-2, (k,)) - np.eye(56)*68/108)/(pi/2)
                    hits.append(float(np.vdot(z, projector @ z).real)/4)
                z = r.unitary(-2, (group,)) @ z
            odd[tag] = hits
        data[name] = dict(accepted=p, odd=odd, marks={k: v*p for k, v in clock.items()})
    return data


def experiment(root=None):
    job = setup()
    expected = predictions()
    data = expected if root is None else r.collider(root, job)
    rng = np.random.default_rng(SEED)

    def sample(n, p, a1):
        p, a1 = r.canonical([p, a1])
        fail, yes, _ = rng.multinomial(n, [1-p, a1, p-a1])
        return [int(fail), int(yes)]

    counts = {}
    for key in NAMES:
        row = data[key]
        p = row["accepted"]
        ref = expected[key]
        for tag in PATHS:
            np.testing.assert_allclose(row["odd"][tag], ref["odd"][tag], atol=1e-12, rtol=0)
        np.testing.assert_allclose([p, *row["marks"].values()],
                                   [ref["accepted"], *ref["marks"].values()], atol=1e-12, rtol=0)
        signs = {k: [sample(SIGN, p, v) for v in group] for k, group in row["odd"].items()}
        marks = {k: sample(TIME, p, v) for k, v in row["marks"].items()}
        counts[key] = dict(signs=signs, fringe=marks)
    return dict(manifest=a.registration()["manifest"],
                seed=SEED, trials=[SIGN, TIME], counts=counts)


def rate(n, counts, miss=False):
    fail, hit = counts
    total = n-fail
    if not 0 <= hit <= total <= n:
        raise ValueError("Check accepted and missed records")
    sent = reader.box(total, n)
    if sent[0] <= 0:
        raise ValueError("Unresolved admission rate")
    value = reader.box(total-hit if miss else hit, n)/sent[::-1]
    return np.clip(value, 0, 1)


def work(row, tag):
    signs = row["signs"][tag]
    if len(signs) != sum(map(len, PATHS[tag])):
        raise ValueError("Check every contact including the unpaired ones")
    return 4*sum(rate(SIGN, c) for c in signs)


def charge(row, tag):
    counts = row["fringe"]
    pulse = rate(TIME, counts["pulse"])
    x = abs(pulse-0.5)
    low = 0 if pulse[0] <= 0.5 <= pulse[2] else min(x)
    envelope = 4*np.array([low, x[1], max(x)])**2

    def phase(key):
        # If d is the loss of contrast, P(miss) = d + (1-d) sin²(phase/2).
        miss = rate(TIME, counts[key], True)
        sine = (miss-envelope[::-1])/(1-envelope[::-1])
        return np.array([acos(1-2*u) for u in np.clip(sine, 0, 1)])

    return phase(tag)-phase("zero")[::-1]


def pilot(data, name, tag):
    i = {"pilot": 5, "other": 6}[name]
    record = reader.question(data, name+"_"+tag)
    x, y = 2*record[i]-1, 2*record[i+2]-1
    if y[0] <= 0:
        raise ValueError("Check the quarter-turn branch")
    values = [atan2(b, a1) for b in y for a1 in x]
    return np.array([min(values), atan2(y[1], x[1]), max(values)])


def common_rate_bound(data, row, name):
    """Lower bound on |pilot phase / charge phase| allowing arbitrary pilot windings."""
    two, four = (charge(row, k) for k in ("report", "one"))
    a2, a4 = (pilot(data, name, k) for k in ("report", "one"))
    # Modulo 2π, twice a quarter turn is a half turn for either sign.
    gap = pi/2 - 2*max(abs(a2-pi/2)) - max(abs(a4-pi/2))
    drift = max(abs(four-2*two[::-1]))
    if gap <= 0:
        return 0.0
    return gap/drift if drift else np.inf


def admission(data):
    """Single-attempt active/blank ratios and expected cost when retrying the same input."""
    law = np.array([0.5, 0.25, 0.25])
    p = reader.box([data["helpers"][k][-1] for k in NAMES[:3]], r.N)
    if p[:, 0].min() <= 0:
        raise ValueError("Unresolved admission")
    weights = law[:, None]*p
    return weights[1:]/weights[0, ::-1], law @ (1/p[:, ::-1])


def render(doc):
    head = json.dumps({k: v for k, v in doc.items() if k != "counts"}, indent=2)
    rows = [f'    "{name}": '+json.dumps(row) for name, row in doc["counts"].items()]
    return head[:-2]+',\n  "counts": {\n'+",\n".join(rows)+"\n  }\n}\n"


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("collider", type=Path)
    cmd.add_argument("--write", action="store_true")
    args = cmd.parse_args()
    record = experiment(args.collider)
    if args.write:
        OUTPUT.write_text(render(record), encoding="utf-8", newline="\n")
    elif render(record) != OUTPUT.read_text(encoding="utf-8"):
        raise ValueError("Check the paired meters")
    data = json.loads(r.OUTPUT.read_bytes())["balanced"]
    ratios, cost = admission(data)
    print("Single-attempt ratios", ratios)
    print("Mean attempts with input held", cost)
    for k, sample in record["counts"].items():
        if k in ("pilot", "other"):
            print(k, "Minimum common rate", common_rate_bound(data, sample, k))
        for label in PATHS:
            print(k, label, work(sample, label), charge(sample, label))
            if k in ("pilot", "other"):
                print("Coherent angle", pilot(data, k, label))
