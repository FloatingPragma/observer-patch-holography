"""Two marks with their full charge and load records. All lost launches count."""

import argparse
import json

import numpy as np

from .. import line
from . import experiment as e, fringes as f, pair, source, two_clocks as t

OUTPUT = e.HERE / "moving.json"
SEED = 202612172209
TRIALS = 2**52
RECEIVER = {"world8": (6, 7), "world12": (9, 11),
            "sphere12": (10, 11), "sphere40": (28, 41), "sphere48": (36, 97),
            "sphere72": (56, 79), "sphere80": (56, 79)}


def counts(rng, rows, binary=False):
    """Round cumulative masses. A separate terminal copy for each row."""
    out = []
    for row in rows:
        prob = np.atleast_1d(row)
        if not (min(prob) >= 0 and prob.sum() <= 1+1e-10):
            raise ValueError("Invalid terminal probabilities.")
        cumulative = np.round(np.cumsum(prob), 8)
        draws = rng.multinomial(2**46, np.diff(np.r_[0., cumulative, 1.]), size=TRIALS >> 46)
        record = draws.sum(axis=0).tolist()
        out.append(record[0] if binary else record)
    return out


def port(clock, site, block, copy=False):
    # The forward pulse is symmetric. Reverse the delay and pulse order
    # at the output, accounting for the alternation of the stored field.
    states = clock.inputs()
    receivers = clock.analysers(site)
    if copy:
        return (abs(receivers)**2 @ abs(block @ states.T)**2).T
    return (abs(receivers @ block @ states.T)**2).T


def sample_clock(rng, values):
    return t.sample_clocks(rng, [values])[0]


def trial(rng, name, n, root):
    key = name+str(n)
    site, target = RECEIVER[key]
    exp = pair.hardware(name, n, root)
    mark = source.entry(name, n)
    hardware = line.run(root, {"timed": [mark]})[0] if root else None
    clock = t.readings(mark, t.hand(name, root), hardware)
    opening = sample_clock(rng, next(clock)[1])
    rows = []
    for (stop, _, block, a, b), (date, values, _) in zip(exp.evolve(t.STOPS), clock, strict=True):
        assert date[0] == stop
        # The last bin includes every nonadjacent placement. A separate
        # sharp control pairs the results of two independent releases.
        p = np.sum(abs(block @ exp.inputs().T)**2, axis=1).T
        separate = abs(a[1:]*b[:-1])**2 + abs(a[:-1]*b[1:])**2
        far = p[4:, n//2:].sum(axis=1)
        row = dict(clock=sample_clock(rng, values), bonds=counts(rng, p[:4]),
                   held=counts(rng, [*far, sum(separate[n//2:])], True))
        rows.append(row)
        if stop == target:
            def observe(copied):
                return [counts(rng, r, True) for r in port(exp, site, block[site], copied)]
            detector = dict(open=observe(False), copied=observe(True))
    order = rng.permutation(len(rows))
    return dict(opening=opening, masked=[rows[i] for i in order],
                key=[t.STOPS[i] for i in order], detector=detector)


def equal(rng, name, root):
    n = source.SIZES[name][-1]
    exp = pair.hardware(name, n, root, "balanced")
    rows = []
    for stop, _, block, _, _ in exp.evolve(t.STOPS):
        # Both orientations of the common-price pair, launched sharply.
        p = np.sum(abs(block[n//2:])**2, axis=(0, 1))
        rows.append([stop, *counts(rng, p, True)])
    return rows


def run(root=None):
    rng = np.random.default_rng(SEED)
    return dict(seed=SEED, trials=TRIALS, clock_trials=f.N,
                launch={k: pair.launch(k, root) for k in source.SIZES},
                arms={k+str(n): trial(rng, k, n, root) for k, sizes in source.SIZES.items()
                      for n in sizes},
                equal={k: equal(rng, k, root) for k in source.SIZES})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.ldc:
        parser.error("Use a Collider checkout to generate the record.")
    data = run(args.ldc)
    if args.write:
        text = json.dumps(data, sort_keys=True, separators=(",", ":")).replace("],[", "],\n[")
        OUTPUT.write_text(text+"\n", encoding="utf-8", newline="\n")
    else:
        assert data == json.loads(OUTPUT.read_bytes())
