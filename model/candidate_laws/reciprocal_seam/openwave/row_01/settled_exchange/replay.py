"""An unconditional exchange between independent strict births in the same history."""
from collections import Counter, deque
from fractions import Fraction as F
from hashlib import sha256
from itertools import product, permutations
import argparse
import json
from pathlib import Path
import struct

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS as Q, ElectricField, repair_terms, swap_term

if not __debug__:
    raise RuntimeError("Checks must run with assertions")

HERE = Path(__file__).resolve().parent
SOURCE = json.loads((HERE / '../contrast_routing/source.json').read_text())
EDGES = tuple(map(tuple, SOURCE['edges']))
IDS = range(SOURCE['owners'])
ACTIVE = (1, 3, 25, 66)
LINK = (1, 25)
COLOURS = ((0, 18, 16), (27, 28, 67))
U, L, D = 4, 5, 6
V = 0


def chart(archive):
    root = archive / 'level1'

    def read(name):
        data = (root / name).read_bytes()
        assert sha256(data).hexdigest() == SOURCE['inputs'][name]
        return data

    assert json.loads(read('manifest.json'))['release'] == SOURCE['release']
    r, n = read('material/rows.u8'), read('material/neighbors.u32')

    def record(a, b):
        s = struct.unpack_from('<III', n, 12*a).index(b)
        assert r[48*a+7] & (1 << s)
        return struct.unpack_from('<H', r, 48*a+8+2*s)[0], r[48*a+4+s]

    rows = []
    for a, b in EDGES:
        h, x = record(a, b)
        k, y = record(b, a)
        assert h == k and h > 0
        rows.append([h, a, b, x, y])
    return sorted(rows)


def prepared():
    word = [V]*len(IDS)
    field = Counter()
    for root, sites in zip(LINK, COLOURS, strict=True):
        word[root] = D
        predecessor = {root: None}
        todo = deque([root])
        while todo:
            i = todo.popleft()
            for a, b in sorted(EDGES):
                if i in (a, b):
                    j = a + b - i
                    if j not in predecessor:
                        predecessor[j] = i
                        todo.append(j)
        for c, i in enumerate(sites, 1):
            word[i] = c
            while i != root:
                j = predecessor[i]
                field[tuple(sorted([i, j]))] += 1 if i < j else -1
                i = j
    return word, ElectricField(EDGES, field)


def read(w, f):
    assert f.divergence() == {i: Q[w[i]] for i in IDS}
    cuts = [sum(q for a, b, q in f.boundary(r)) for r in
            [[i] for i in ACTIVE] + [ACTIVE[:2], ACTIVE[2:]]]
    assert all(x.denominator == 1 for x in cuts)
    return list(map(int, cuts))


def exchange(w, f, a, b):
    term = swap_term(w[a], w[b], f.read(a, b))
    change = term.flux - term.prior_flux
    f.apply_term(a, b, term)
    w[a], w[b] = term.left, term.right
    assert change == f.read(a, b) - term.prior_flux == -f.read(b, a) - term.prior_flux
    return change


def trial(rows, branches):
    w, f = prepared()
    opening = read(w, f)
    assert [(a, b) for _, a, b, *_ in rows if {w[a], w[b]} == {V, D}] == [(25, 66), (1, 3)]
    probability = F(1)
    services = []
    for rank, a, b, *_ in rows:
        terms = repair_terms(w[a], w[b], f.read(a, b))
        if len(terms) > 1:
            t = terms[branches[LINK.index(a)]]
            assert len(terms) == 4 and abs(t.amplitude) == F(1, 2)
            probability *= F(1, 4)
            services.append([rank, a, b, *t.collar, t.left, t.right])
        else:
            t, = terms
            assert t.amplitude == 1 and t.flux == t.prior_flux
        f.apply_term(a, b, t)
        w[a], w[b] = t.left, t.right
    assert len(services) == 2 and probability == F(1, 16)
    before = read(w, f)
    saved, links = w.copy(), [f.read(*e) for e in EDGES]
    # Verify the gap on each fresh pair. Restore all links before the test.
    calibration = []
    for a, b in (ACTIVE[:2], ACTIVE[2:]):
        gain = exchange(w, f, a, b)
        assert exchange(w, f, a, b) == -gain
        calibration.append(int(gain))
    assert w == saved and [f.read(*e) for e in EDGES] == links
    g = abs(calibration[0])
    assert g == abs(calibration[1]) and g > 0
    shift = exchange(w, f, *LINK)
    after = read(w, f)
    assert after[-2]-before[-2] == before[-1]-after[-1] == shift
    assert before[-2:] == opening[-2:]
    assert shift in (0, g, -g)
    # Keeping the reference sharp, check every regional boundary once per word.
    checks = 0
    for mask in range(16):
        r = [a for i, a in enumerate(ACTIVE) if mask >> i & 1]
        assert f.enclosed(r) - sum(Q[saved[a]] for a in r) == (
            shift * ((1 in r) - (25 in r)))
        for p in set(permutations(saved[a] for a in ACTIVE)):
            diff = sum(Q[p[i]]-Q[saved[a]] for i, a in enumerate(ACTIVE) if a in r)
            assert diff % g == 0
            checks += 1
    assert exchange(w, f, *LINK) == -shift
    assert w == saved and [f.read(*e) for e in EDGES] == links
    return dict(services=services, calibration=calibration, opening=opening,
                settled=before, compared=after, shift=int(shift), checks=checks)


def material_meter():
    # Arithmetic calibration. Evaluate all twelve material matrices before
    # reading the deployed electric response. The double uses the determinant.
    import numpy as np
    from model.candidate_laws.reciprocal_seam.particles.standard_model.gauge_mass_constraints import port_service
    turns = port_service()
    assert len(turns) == 12
    total = sum(turns)/2  # six times the mean
    assert np.max(np.abs(total-np.diag([2, 2, 2, -3, -3]))) < 1e-12
    single = [int(round(x.real)) for x in np.diag(total)]
    return [0, *single, sum(single[-2:])]


def inventory(w, region, meter):
    c = sum(1 <= w[i] <= 3 for i in region)
    weak = sum((0, 0, 0, 0, 1, 1, 2)[w[i]] for i in region)
    k = sum(w[i] in (L, D) for i in region)
    y = sum(meter[w[i]] for i in region)
    assert y == 2*c-3*weak
    return (c, weak, k, y)


def foreign():
    meter = material_meter()
    w, f = prepared()
    # Exchange three colours against one double and two empty positions.
    # The cut on the original colour owners gains D and two vacancies.
    region = COLOURS[0]
    init = f.enclosed(region)
    start = inventory(w, region, meter)
    records = []
    for path in [(18, 1), (0, 3), (16, 12)]:
        a, b = path
        assert (min(path), max(path)) in EDGES
        exchange(w, f, a, b)
        read(w, f)
        changes = [j-i for i, j in zip(start, inventory(w, region, meter), strict=True)]
        records.append([a, b, *changes, int(f.enclosed(region)-init)])
    assert records[-1][2:] == [-3, 2, 1, -12, -6]
    # On a fresh copy the three colours and the double all leave the same
    # region for vacancies. Intermediate sites return their original stocks.
    w, f = prepared()
    region = (18, 0, 16, 1)
    def displace(path):
        steps = list(zip(path, path[1:]))
        assert w[path[-1]] == V
        for a, b in steps + steps[-2::-1]:
            exchange(w, f, a, b)
        read(w, f)
    initial = f.enclosed(region)
    start = inventory(w, region, meter)
    for path in [(16, 12), (0, 4), (18, 28, 31), (1, 3)]:
        displace(path)
    assert all(w[i] == V for i in region)
    final = f.enclosed(region)
    assert initial == final == 0
    together = [j-i for i, j in zip(start, inventory(w, region, meter), strict=True)]
    assert together == [-3, -2, -1, 0]
    return dict(six_times_port_mean=meter, opposite_flows=records,
                together=[*together, int(final-initial)])


def controls():
    rows = {}
    for name, u, l in [('registered', 0, -3), ('reverse', -3, 0),
                       ('quarter', F(-3, 4), F(-9, 4)), ('equal', F(-3, 2), F(-3, 2)),
                       ('opposite', 1, -1)]:
        g = l - u
        # Relative to two equal singles at the same sites.
        pre = [[l, -u], [u, -l]]
        post = [[g, 0], [0, g], [-g, 0], [0, -g]]
        assert list(map(sum, pre)) == [g, -g]
        assert {sum(pair) for pair in post} == {g, -g}
        rows[name] = dict(parent=str(l+u), gap=str(g),
                          frozen=[list(map(str, s)) for s in pre],
                          strict=[list(map(str, s)) for s in post])
    return rows


def residual():
    # Diagnostic only. Subtract the measured mean response per weak load.
    w, f = prepared()
    a = exchange(w, f, 3, 1)
    assert a == -exchange(w, f, 3, 1)
    beta = a / 2
    assert beta == F(Q[D], 2)
    out = []
    for ref in (U, L):
        start = [Q[i]-Q[ref] for i in (D, V)]
        r = [start[0]-beta, start[1]+beta]
        after = [[Q[t.left]-Q[ref], Q[t.right]-Q[ref]]
                 for t in repair_terms(D, V)]
        assert all(sum(s) == sum(start) and 0 in s for s in after)
        assert r[0] == r[1] == F(sum(start), 2)
        out.append(dict(reference=ref, raw=start, adjusted=list(map(str, r)), settled=after))
    return dict(parent=int(a), per_load=str(beta), records=out)


def measure(source):
    assert [x for x in source if x[1:3] in ([1, 3], [25, 66], [1, 25])] == [
        [8, 25, 66, 18, 24], [9, 1, 25, 6, 9], [36, 1, 3, 18, 24]]
    assert len(source) == len(EDGES) == 105
    assert {tuple(x[1:3]) for x in source} == set(EDGES)
    trials = [trial(source, ij) for ij in product(range(4), repeat=2)]
    counts = Counter(t['shift'] for t in trials)
    assert counts == {-3: 4, 0: 8, 3: 4}
    return dict(release=SOURCE['release'], manifest=SOURCE['inputs']['manifest.json'],
                schedule=source, trials=trials, histogram={str(k): counts[k] for k in sorted(counts)},
                other_composition=foreign(), arithmetic=controls(), diagnostic=residual())


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive', type=Path)
    p.add_argument('--write', action='store_true')
    args = p.parse_args()
    out = HERE / 'readings.json'
    if args.write and not args.archive:
        p.error('Regeneration requires the archive.')
    source = chart(args.archive) if args.archive else json.loads(out.read_text())['schedule']
    data = measure(source)
    if args.write:
        out.write_text(json.dumps(data, indent=2)+'\n')
    else:
        assert data == json.loads(out.read_text())
    print(data['histogram'], data['other_composition'])
