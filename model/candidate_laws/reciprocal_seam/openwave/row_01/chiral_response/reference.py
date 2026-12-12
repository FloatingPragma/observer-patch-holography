"""Does a measured exchange supply a local pairing? Exact four-path calculation."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import argparse
import json

from model.candidate_laws.reciprocal_seam.openwave.row_01.settled_exchange import replay as r
from model.experiments.joined_seam.replay import charged_write

if not __debug__:
    raise RuntimeError("Checks require assertions")

HERE = Path(__file__).resolve().parent
DIRECT = ((1, 25),)
LEG = ((1, 18), (18, 28), (28, 66), (66, 25))
OTHER = LEG + LEG[-2::-1]
# The four amplitudes, in halves, of (I + i S_return)(I - i S_direct)/2.
ARMS = [((), (1, 0)), (DIRECT, (0, -1)), (None, (0, 1)), (None, (1, 0))]


def inventory(word):
    # D carries one of each weak type. Count each colour separately.
    return tuple(word.count(i) + int(i in (r.U, r.L))*word.count(r.D) for i in range(1, 6))


def support():
    counts = [0, 0, 0]
    for a, b in product(range(7), repeat=2):
        for j, ts in enumerate((r.repair_terms(a, b), (r.swap_term(a, b),))):
            for t in ts:
                assert t.amplitude != 0
                assert inventory([t.left, t.right]) == inventory([a, b])
                counts[j] += 1
        for (_, _, i, k), amp in charged_write(a, b).items():
            assert amp != 0 and inventory([i, k]) == inventory([a, b])
            counts[2] += 1
    return counts


def opening(branch):
    schedule = json.loads((r.HERE / 'readings.json').read_text())['schedule']
    w, f = r.prepared()
    history = []
    for rank, a, b, *_ in schedule:
        if rank > 9:
            break
        terms = r.repair_terms(w[a], w[b], f.read(a, b))
        if len(terms) > 1:
            assert (rank, a, b) == (8, 25, 66)
            t = terms[branch]
            history.append([*t.collar, t.left, t.right])
        else:
            t, = terms
        f.apply_term(a, b, t)
        w[a], w[b] = t.left, t.right
    assert len(history) == 1 and w[1] == r.D and w[25] in (r.U, r.L)
    r.read(w, f)
    return w, f, history[0]


def propagate(w, f, path, q):
    """Track every shifted link. Compare the deployed rule with its own engine."""
    x = w.copy()
    change = defaultdict(F)
    native = q == r.Q
    if native:
        start = {e: f.read(*e) for e in r.EDGES}
        links = r.ElectricField(r.EDGES, start)
    for a, b in path:
        edge = min(a, b), max(a, b)
        assert edge in r.EDGES
        delta = q[x[b]]-q[x[a]]
        change[edge] += delta if a < b else -delta
        if native:
            assert r.exchange(x, links, a, b) == delta
        else:
            x[a], x[b] = x[b], x[a]
    assert all(x[i] == w[i] for i in r.IDS if i not in (1, 25))
    assert x[1] == (w[25] if len(path) % 2 else w[1])
    if native:
        assert all(links.read(*e) == start[e]+change[e] for e in r.EDGES)
        r.read(x, links)
    return tuple(x), tuple(sorted((e, v) for e, v in change.items() if v))


def recombine(w, f, q, route, mark=False):
    amps = defaultdict(lambda: [0, 0])
    for j, (path, (a, b)) in enumerate(ARMS):
        if path is None:
            path = route if j == 2 else DIRECT+route
        word, links = propagate(w, f, path, q)
        pair = amps[word, links, (j % 2 if mark else 0)]
        pair[0] += a
        pair[1] += b
    probs = defaultdict(F)
    for (x, _, _), (a, b) in amps.items():
        probs[x[1]] += F(a*a+b*b, 4)
    assert sum(probs.values()) == 1
    return probs[r.D]


def erasers(overlap):
    # A tests (D - i a W)/sqrt(2), B tests (W + b D)/sqrt(2).
    # The two remaining link kets have amplitudes 1 and ab in units 1/sqrt(8).
    probs = {(a, b): F(2+2*a*b*overlap, 8) for a, b in product((1, -1), repeat=2)}
    for sign in (-1, 1):
        assert sum(v for (a, b), v in probs.items() if a == sign) == F(1, 2)
        assert sum(v for (a, b), v in probs.items() if b == sign) == F(1, 2)
    return list(map(str, probs.values()))


def study():
    trials = []
    for branch in range(4):
        w, f, strict = opening(branch)
        # Compare the intermediate material calculation with the completed
        # quiet service. No electric link update is assigned to staging.
        stage = charged_write(w[1], w[25])
        assert set(stage) == {(0, 1, w[25], r.D), (1, 1, r.D, w[25])}
        assert all(a**2 == F(1, 2) for a in stage.values())
        quiet, = r.repair_terms(w[1], w[25])
        assert (quiet.left, quiet.right, quiet.flux) == (r.D, w[25], 0)
        row = dict(strict=strict, intermediate=[list(x) for x in stage],
                   completed=[quiet.left, quiet.right], rules={})
        rules = {'registered': r.Q, 'quarter': (0, 1, 1, 1, F(-3, 4), F(-9, 4), -3),
                 'half': (0, 1, 1, 1, F(-3, 2), F(-3, 2), -3)}
        for label, q in rules.items():
            x, delta = propagate(w, f, DIRECT, q)
            shift = q[w[25]]-q[r.D]
            assert (delta == ()) == (shift == 0)
            # A reduced off-diagonal term needs identical records at every other site.
            local = int(all(w[i] == x[i] for i in r.IDS if i != 1) and not delta)
            assert w[25] != x[25] and local == 0
            env = lambda z: inventory([v for i, v in enumerate(z) if i != 1])
            outside = tuple(b-a for a, b in zip(env(w), env(x), strict=True))
            assert outside == inventory([r.U+r.L-w[25]])
            assert sum(n*t for n, t in zip(outside, q[1:6], strict=True)) == -shift
            loop = propagate(w, f, DIRECT+OTHER, q)[1]
            assert len(loop) == (0 if shift == 0 else 5)
            assert all(abs(v) == abs(shift) for _, v in loop)
            same = recombine(w, f, q, DIRECT)
            alt = recombine(w, f, q, OTHER)
            marked = recombine(w, f, q, OTHER, mark=True)
            assert same == 1 and marked == F(1, 2)
            assert alt == (1 if not shift else F(1, 2))
            row['rules'][label] = dict(shift=str(shift), local_visibility=local,
                exported=list(outside),
                returned=list(map(str, (same, alt, marked))),
                loop=[[a, b, str(v)] for (a, b), v in loop],
                joint_signs=erasers(int(not delta)), marked_signs=erasers(0))
        trials.append(row)
    return dict(release=r.SOURCE['release'], manifest=r.SOURCE['inputs']['manifest.json'],
                term_counts=support(), trials=trials)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--write', action='store_true')
    target = HERE / 'reference.json'
    data = study()
    if p.parse_args().write:
        target.write_text(json.dumps(data, indent=2)+'\n')
    else:
        assert data == json.loads(target.read_text())
    for trial in data['trials']:
        print(trial['strict'], trial['rules']['registered']['returned'])
