"""Compare five spatial cosines on one ruler against one rest frequency and speed."""

import argparse
import json
from pathlib import Path

import numpy as np

from . import line, meters, reader as d, experiment as e

SEED = 202612171821
STOPS = (*range(10), 21, 22, 23)
OUTPUT = line.HERE / "bands.json"


def probabilities(root=None):
    names = ("world12", "sphere12")
    entries = [dict(line.runs())[name] for name in names]
    pulse, _, parked = meters.calibration([12, 12], root)
    stream = line.collider(root, entries) if root is not None else map(line.oph, entries)
    for key, steps, phase in zip(names, stream, parked, strict=True):
        u = np.eye(12)
        for step in steps:
            u = step @ u
        # The whole swaps that move the launch act as permutations
        # on the line and fix the parked arm up to the common price.
        table = []
        for t in STOPS:
            branches = np.stack((np.diag(np.linalg.matrix_power(u, t)),
                                 np.full(12, phase**(len(steps)*t))))
            ports = pulse @ (pulse[:, :1]*branches)
            table.append(abs(ports.T)**2)
        yield key, np.array(table)


def experiment(root=None):
    rng = np.random.default_rng(SEED)
    shots = {}
    for key, table in probabilities(root):
        rows = []
        for stops in table:
            rows.append([rng.multinomial(e.TRIALS, np.round([a, b, 1-a-b], 10)).tolist()
                         for a, b in stops])
        shots[key] = rows
    return dict(seed=SEED, trials=e.TRIALS, stops=list(STOPS), openings=meters.register(), shots=shots)


def box(x, radius):
    return np.array([x-radius, x+radius])


def quotient(x, y):
    if y[0] <= 0:
        raise ValueError("Unresolved denominator")
    z = x[:, None]/y
    return np.array([z.min(), z.max()])


def product(x, y):
    z = x[:, None]*y
    return np.array([z.min(), z.max()])


def intersection(a, b):
    lo, hi = max(a[0], b[0]), min(a[1], b[1])
    if hi < lo:
        raise ValueError("Incompatible phase intervals")
    return np.array([lo, hi])


def cosine(lo, hi):
    values = list(np.cos([lo, hi]))
    for k in range(int(np.ceil(lo/np.pi)), int(np.floor(hi/np.pi))+1):
        values.append((-1)**k)
    return np.array([min(values), max(values)])


def decode(values):
    """Use only the first two odd stops to pick each later inverse branch."""
    y = {t: box(z, 2*d.EPS) for t, z in zip(STOPS, values, strict=True)}
    ratio = quotient(y[3], y[1])
    if ratio[0] <= -3 or ratio[1] >= 1:
        raise ValueError("Unresolved short branch")
    omega = np.arccos(np.sqrt((3+ratio[::-1])/4))
    for t in (21, 23):
        lo, hi = np.floor(t*omega/np.pi).astype(int)
        if lo != hi:
            continue
        target = product(quotient(y[t], y[1]), np.cos(omega[::-1]))
        local = intersection(target if lo % 2 == 0 else -target[::-1],
                             np.array([-1, 1]))
        arc = (np.arccos(local[::-1])+lo*np.pi)/t
        omega = intersection(omega, arc)
    # Check every remaining stop including the even cancellations.
    for t in STOPS:
        predicted = (product(quotient(y[1], np.cos(omega[::-1])), cosine(*(omega*t)))
                     if t % 2 else np.zeros(2))
        intersection(predicted, y[t])
    return omega


def read(rows):
    counts = np.asarray(rows)
    if counts.shape != (len(STOPS), 12, 3) or counts.min() < 0 or np.any(counts.sum(2) != e.TRIALS):
        raise ValueError("All launches and outcomes are required")
    response = (counts[:, :, 1]-counts[:, :, 0])/e.TRIALS
    modes = np.arange(1, 6)
    k = modes*np.pi/12
    weights = np.cos(np.outer(2*np.arange(12)+1, k))/12
    omega = np.array([decode(y) for y in (response @ weights).T])
    vertical = k[:, None]**2/omega[:, ::-1]
    slopes = []
    for i in range(1, len(k)):
        slopes.append(quotient(vertical[i]-vertical[0, ::-1], omega[i]-omega[0, ::-1]))
    return omega, np.array(slopes)


def render(doc):
    head = json.dumps({k: v for k, v in doc.items() if k != "shots"}, indent=1)
    records = []
    for key, rows in doc["shots"].items():
        block = ",\n".join("   "+json.dumps(row) for row in rows)
        records.append(f'  "{key}": [\n'+block+"\n  ]")
    return head[:-2]+',\n "shots": {\n'+",\n".join(records)+"\n }\n}\n"


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    doc = experiment(args.collider)
    text = render(doc)
    if args.write:
        OUTPUT.write_text(text, encoding="utf-8", newline="\n")
    elif text != OUTPUT.read_text(encoding="utf-8"):
        raise ValueError("Check replay of the spatial cosines")
    for name, sample in doc["shots"].items():
        frequencies, slopes = read(sample)
        print(name, frequencies, slopes)
