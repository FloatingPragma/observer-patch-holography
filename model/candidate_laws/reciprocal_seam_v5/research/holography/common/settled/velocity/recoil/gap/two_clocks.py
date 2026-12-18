"""Two local instruments on the charged release. Keep the date key out of the reader."""

import argparse
from itertools import pairwise
import json

import numpy as np

from .. import line
from . import experiment as e, fringes as f, source as s

OUTPUT = e.HERE / "clocks.json"
SEED = 202612172051
STEP = 170
STOPS = sorted((*e.STOPS, 13, 29, 53, 97))
COLOUR = {"world": [1600534771, 1600534768, 1600534724], "sphere": [2561, 2572, 2566]}


def register(name):
    old, *_ = s.route(name)
    homes = COLOUR[name]
    assert not set(old) & set(homes)
    links = list(pairwise([old[-2], *homes]))
    if name == "world":
        edges, _ = s.source.local()
        for i, j in links:
            assert edges[i][j] == (edges[j][i][0], 0)
        ranks = [edges[i][j][0] for i, j in links]
    else:
        _, priority = line.v.sphere(4)
        ranks = [priority[frozenset(e)] for e in links]
    assert ranks[1] != ranks[2]
    return dict(sites=homes, attachment=old[-2], ranks=ranks)


def hand(name, root=None):
    a, b = register(name)["ranks"][1:]
    job = dict(tag=2, background=1, initial=[0, 0], order=[0, 1] if a < b else [1, 0])
    before, after = line.oph(job)
    if root:
        x, y = next(line.collider(root, [job]))
        np.testing.assert_allclose([x, y], [before, after], atol=2e-13, rtol=0)
        return y @ x
    return after @ before


def readings(mark, colour, hardware, step=STEP, stops=STOPS):
    turns, split, hold = e.matrices(mark, hardware)
    # Disjoint active edges. A colour swap between equal charges adds no
    # electric term. Its two activations finish before the next list.
    assert len(turns) >= 2
    move = np.linalg.multi_dot(list(turns[::-1]))

    def colour_hit(i):
        p = abs(np.linalg.matrix_power(colour, i)[0, 0])**2
        # Restore the proven dyadic grid before forming mixtures. The
        # sixth probability is exactly halfway between sampling bins.
        if 1 <= i <= 16:
            denominator = 1 << (2*i-1)
            exact = round(p*denominator)/denominator
            assert abs(exact-p) < 1e-12
            return exact
        return p

    def charge_hit(k):
        return abs((split @ (hold**k*split[:, 0]))[1])**2

    for t in (0, *stops):
        k = len(turns)*t
        clocks = [colour_hit(t+j) for j in range(7)]
        clocks += [charge_hit(k+j*step) for j in range(4)]
        u = np.linalg.matrix_power(move, t)
        # Separate copies. Read either the return or the far half.
        motion = [p for i in (0, 3) for p in (abs(u[i, i])**2, sum(abs(u[len(u)//2:, i])**2))]
        yield (t, k), np.array(clocks), np.array(motion)


def sample_clocks(rng, rows):
    # Round exact half-grid ties up, independently of the gate library.
    centres = np.floor(np.asarray(rows)*f.GRID+.5).astype(np.int64)
    return f.sample(rng, centres).tolist()


def run(root=None):
    rng = np.random.default_rng(SEED)

    def sample(rows):
        p = np.asarray(rows)
        assert np.min(p) >= 0 and np.max(p) < 1+1e-11
        return sample_clocks(rng, p)

    cases = [(name, n, s.entry(name, n)) for name, sizes in s.SIZES.items() for n in sizes]
    native = line.run(root, {"timed": [row for _, _, row in cases]}) if root else [None]*len(cases)
    hands = {key: hand(key, root) for key in s.SIZES}
    outputs = {}
    for (name, n, row), hardware in zip(cases, native, strict=True):
        opening, *jobs = readings(row, hands[name], hardware)
        rng.shuffle(jobs)
        key, clocks, motion = zip(*jobs, strict=True)
        mixture = (clocks[0]+clocks[1])/2
        outputs[name+str(n)] = dict(open=sample([opening[1]])[0], clocks=sample(clocks),
                                    mixture=sample([mixture])[0], motion=sample(motion),
                                    dates=[list(x) for x in key])
    return dict(trials=f.N, seed=SEED, step=STEP, sites={k: register(k) for k in s.SIZES},
                arms=outputs)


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
