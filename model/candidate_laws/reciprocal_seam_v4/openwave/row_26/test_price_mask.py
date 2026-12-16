"""Independent checks on the complete colour and location word basis."""

from fractions import Fraction
from functools import reduce
from itertools import product
import json
from pathlib import Path

import numpy as np

from . import five_sites, price_mask as trial


def tensor(letters):
    z = np.diag([1, -1, 0])
    d = np.diag([0, 1, -1])

    def axis(a, b, phase):
        left, right = np.eye(3)[[a - 1, b - 1]]
        xy = phase * np.outer(left, right)
        return xy + xy.conj().T

    axes = dict(Z=z, D=d, U=axis(2, 3, 1j), V=axis(1, 3, 1j), X=axis(1, 3, 1))
    return reduce(np.kron, (axes[ch] for ch in letters))


def test_replay():
    report = json.loads(Path(trial.__file__).with_suffix(".json").read_bytes())
    assert json.loads(json.dumps(trial.certificate(), default=int)) == report
    cases = report["examples"]
    words = [
        w[:j] + (5,) + w[j:] for j in range(5) for w in product((1, 2, 3), repeat=4)
    ]
    ix = {w: i for i, w in enumerate(words)}
    perm = np.array(
        [[ix[w[:k] + (w[k + 1], w[k]) + w[k + 2 :]] for w in words] for k in range(4)]
    )
    # Verify the compressed location rule against the actual gauge writes
    # over every conserved population, including all three-colour sectors.
    for w in words[162:243]:
        if tuple(sorted(w[:2] + w[3:])) != w[:2] + w[3:]:
            continue
        s = five_sites.sector(w, bias=2)
        assert all(sum(i * i for i in flux) == 16 for flux in s.fluxes)
        indices = [s.owners.index(h) for h in five_sites.PATH]
        ids = np.array([ix[tuple(a[k] for k in indices)] for a in s.words])
        for k, e in enumerate(five_sites.EDGES):
            np.testing.assert_array_equal(perm[k, ids], ids[s.swaps[s.edges.index(e)]])

    probes = []
    for case in cases.values():
        terms = case["terms"]
        probes.append(
            sum(n * tensor(w) for w, n in terms.items())
            / (16 * sum(map(abs, terms.values())))
        )
    gammas = np.stack(probes)

    def mean(a, b):
        val = np.einsum("cij,ji->c", gammas, a.conj().T @ b)
        assert abs(val.imag).max() < 1e-14
        return val.real

    def frequencies(items):
        return [float(Fraction(x)) for x in items]

    # Include two full sweeps past the seventh price test.
    v = np.eye(405, dtype=complex)[:, 162:243]
    for t in range(1, 12):
        k = (t - 1) % 2
        a, b = perm[k], perm[k + 2]
        rates = np.stack([mean(v, v[p]) for p in (a, b, a[b])], axis=1)
        for i, (last, case) in enumerate(cases.items()):
            if t <= int(last):
                np.testing.assert_allclose(rates[i], 0, rtol=0, atol=1e-14)
            if t == int(last) + 1:
                np.testing.assert_allclose(
                    rates[i], frequencies(case["next_signs"]), rtol=0, atol=1e-14
                )
        np.testing.assert_allclose(rates[1:, :2], 0, rtol=0, atol=1e-14)
        for p in (a, b):
            v = (v + 1j * v[p]) / (1 + 1j)
        if t <= 4:
            lower = np.stack([mean(part, part) for part in np.split(v, 5)], axis=1)
            expected = [
                frequencies(case.get(f"lower{t}", ["0"] * 5)) for case in cases.values()
            ]
            np.testing.assert_allclose(lower, expected, rtol=0, atol=1e-14)
