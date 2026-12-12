"""Exact work spectroscopy without matching outcomes between settings."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import comb
from pathlib import Path

import numpy as np

from .measure import HERE, ROOT, chart, columns, prepared, trial

if not __debug__:
    raise RuntimeError("Checks require assertions.")


def difference(seq):
    n = len(seq)-1
    return sum((-1)**(n-i) * comb(n, i)*x for i, x in enumerate(seq))


def infer(panel):
    """Use only idle, whole and the anonymous list at each setting."""
    assert len(panel) == 5
    gaps = [full-idle for idle, full, _ in panel]
    step = gaps[1] - gaps[0]
    if not step or any(x != gaps[0]+step*i for i, x in enumerate(gaps)):
        raise ValueError("Need a nonzero affine parent contrast")
    lines = []
    for idle, full, shots in panel:
        assert all(p > 0 for p, _ in shots) and sum(p for p, _ in shots) == 1
        lines.append([(p, (x-idle)*(x-full)) for p, x in shots])
    m2 = [sum(p*x for p, x in row) for row in lines]
    m4 = [sum(p*x**2 for p, x in row) for row in lines]
    return difference(m2[:3])/(2*step**2), difference(m4)/(24*step**4)


def signed_alias(settings):
    """Representable slope/intercept mixtures, one sign of parity per list."""
    n = len(settings)
    assert n in (2, 4)
    groups = [[], []]
    for mask in range(1 << n):
        size = mask.bit_count()
        # Full slope 2. For n=4 take odd subsets as the unsplit list.
        m = size+1-n//2
        b = -sum(x for i, x in enumerate(settings) if mask & (1 << i))
        groups[(size+n//2-1) % 2].append((F(m), F(b)))
    assert {m for m, b in groups[0]} == {0, 2}
    assert any(m == 1 for m, b in groups[1])

    def records(group, t):
        return sorted(b+t*m for m, b in group)

    for t in settings:
        assert records(groups[0], t) == records(groups[1], t)
    return groups


def control(lines, x):
    return F(), 2*x, [(F(1, len(lines)), b+m*x) for m, b in lines]


def archive_panel():
    data = json.loads((HERE/'readings.json').read_text())
    for name, digest in data['hashes'].items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == digest
    path = ROOT/'runs/level1-seed2026120113.npz'
    info = json.loads((ROOT/'openwave/row_14/paired_work/full.json').read_text())
    graph, c, T = chart(path, info['chart'])
    edges = sorted(graph.edges)
    j = edges.index((25, 66))
    face = int(np.flatnonzero(c.C[j])[0])
    ring = (c.C[:, face]*c.C[j, face]).astype(object)
    _, field = prepared()
    tree = np.array([F(field.read(*e)) for e in edges])
    native = columns(None)
    for key in ('wasm_sha256', 'reader_sha256'):
        assert native[key] == data[key]
    idle, = native['withhold'][6][0]
    swap, = native['exchange'][6][0]
    strict = native['repair'][6][0]
    assert strict == data['strict_columns']
    panel = []
    for i in range(5):
        field_in = tree + ring*F(i)
        def read(term):
            return trial(c, T, field_in, j, F(term['changeThirds']), [])[0]
        shots = [(F(t['amplitudeHalves'], 2)**2, read(t)) for t in strict]
        panel.append((read(idle), read(swap), shots))
    return panel, face, data['level1_manifest_sha256']


def transform(panel, offsets, gain):
    calibrated = []
    for k, (a, b, shots) in enumerate(panel):
        obs = [(p, gain*x+offsets[i]) for i, (p, x) in enumerate(shots)]
        # Vary the display order between settings.
        turn = k % len(obs)
        calibrated.append((gain*a+13, gain*b-5, obs[turn:] + obs[:turn]))
    return calibrated


def study():
    panel, face, manifest = archive_panel()
    biased = transform(panel, [2, 5, -1, 7], F(-11, 3))
    assert infer(panel) == infer(biased) == infer(biased[::-1]) == (0, 0)
    tests = {}
    for label, x in [('quarter', F(1, 4)), ('half', F(1, 2)), ('third', F(1, 3)),
                     ('reversed', F(-1, 2))]:
        # Complementary shares and arbitrary costs. This is arithmetic, not archive data.
        test = [control([(2*x, 5), (2-2*x, 1)], F(t)) for t in range(5)]
        assert infer(test) == (x*(x-1), (x*(x-1))**2)
        tests[label] = infer(test)
    alias = signed_alias([F(x) for x in range(4)])
    menus = [[control(group, F(t)) for t in range(5)] for group in alias]
    assert infer(menus[0]) == (0, 0) and infer(menus[1]) == (0, F(3, 16))
    tests['alias_split'] = infer(menus[1])
    # A rare equal split on an otherwise whole source.
    p = F(1, 10**6)
    rare = [(F(), 2*t, [((1-p)/2, F()), ((1-p)/2, 2*t), (p, t)]) for t in map(F, range(5))]
    assert infer(rare) == (-p/4, p/16)
    tests['rare_half'] = infer(rare)
    # Limits of the inference. Add a gain-dependent offset to turn a half into
    # either endpoint. Also vary the mixture and choose a different intercept
    # b=-k for each setting k. Each list then equals the idle response.
    tilted = [control([(1-1, 0), (1+1, 0)], F(t)) for t in range(5)]
    variable = [control([(1, -t)], F(t)) for t in range(5)]
    assert infer(tilted) == infer(variable) == (0, 0)
    drifting = panel.copy()
    a, b, obs = drifting[-1]
    drifting[-1] = a, b+1, obs
    try:
        infer(drifting)
    except ValueError:
        pass
    else:
        raise AssertionError("Non-affine calibration accepted")
    return dict(manifest=manifest, link=[25, 66], face=face, panel=panel,
                with_offsets=biased, scores=infer(panel), controls=tests,
                four_setting_alias=alias, indistinguishable_if_cost_tilts=infer(tilted),
                indistinguishable_if_mixture_varies=infer(variable))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    payload = json.dumps(study(), indent=2, default=str)+'\n'
    dest = Path(__file__).with_name('no_label.json')
    if args.write:
        dest.write_text(payload)
    else:
        assert payload == dest.read_text()
    result = json.loads(payload)
    print(result['link'], result['scores'], result['controls'])
