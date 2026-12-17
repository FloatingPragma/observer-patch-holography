"""Can the first reflected pulses order the same stations by distance?"""

import json
from fractions import Fraction
from itertools import combinations, permutations, product

import sympy as sp

from . import beacon_source as src
from .registration import digest


def apparatus(data):
    read = src.chart()
    f = data["field"]
    names = data["names"]
    idx = {}

    def other(d):
        i, k = d
        j, live = read(i)[k]
        q = src.fork.OTHER[k]
        assert live and read(j)[q] == (i, True)
        return j, q

    for l, k in [("P", p) for _, p, *_ in data["links"]] + list(src.TAPS.items()):
        t = names[l], k
        for d in (t, other(t)):
            if d not in idx:
                idx.update(
                    dict.fromkeys(src.fork.cells(read, d), len(set(idx.values())))
                )
    eye = sp.eye(7)

    def column(l, k):
        d = names[l], k
        return eye[:, idx[d]] - eye[:, idx[other(d)]]

    D = sp.diag(*(1 / sp.Integer(z) for z in f["weights"]))
    return read, column, D, sp.Matrix(f["laplacian"])


def echoes(bank, D, L):
    # Supply an initial signed magnetic impulse. A mirror adds local
    # feedback to flux after each record. Its sign is a control.
    def drive(i, j, gain):
        flux = bank[:, i]
        q = flux * 0
        out = []
        for _ in range(5):
            flux -= L * q / 3
            q += D * flux / 3
            a = bank.T * q
            out.append(a[i])
            flux += gain * bank[:, j] * a[j]
        return sp.Matrix(out)

    def onset(x):
        return next([n, str(v)] for n, v in enumerate(x, 1) if v)

    # The first transfer takes at most two writes. Only this part of
    # the propagator is needed for the full-network onset identities.
    k = bank.T * D * bank / 3
    u = 2 * k - bank.T * D * L * D * bank / 27
    out = {}
    for i, j in permutations(range(3), 2):
        n, value = (1, k[j, i]) if k[j, i] else (2, u[j, i])
        assert value and k[j, j] > 0
        plus, zero, minus = (drive(i, j, gain) for gain in (1, 0, -1))
        odd = onset((plus - minus) / 2)
        even = onset((plus + minus) / 2 - zero)
        assert odd == [2 * n, str(value**2)]
        assert even == [2 * n + 1, str(value**2 * k[j, j])]
        out[i, j] = {"odd": odd, "even": even}
    return out


def lower_gap(long, short):
    # Lower bound on twice the directed round-trip half-difference in
    # sender counts, allowing a fixed launch delay and unknown waits.
    return 2 * long["odd"][0] - long["even"][0] - short["odd"][0]


def make():
    data = src.read()
    names = data["names"]
    read, column, D, L = apparatus(data)
    experiments = []
    smallest = []
    for a, b in combinations("KVW", 2):
        (p,) = [p for l, p, *_ in data["links"] if l not in (a, b)]

        def options(l):
            return sorted(
                i for i, (j, live) in read(names[l]).items() if live and j != names["P"]
            )

        results = set()
        for r, s in product(options(a), options(b)):
            taps = {"P": p, a: r, b: s}
            owners = [
                j for l, t in taps.items() for j in (names[l], read(names[l])[t][0])
            ]
            assert len(set(owners)) == 6
            signal = echoes(sp.Matrix.hstack(*(column(*d) for d in taps.items())), D, L)
            lab = "P" + a + b
            timings = {lab[i] + lab[j]: z for (i, j), z in signal.items()}
            gaps = {}
            for i in (a, b):
                j = b if i == a else a
                gaps[i] = [
                    lower_gap(timings[i + "P"], timings[i + j]),
                    lower_gap(timings[i + j], timings[i + "P"]),
                ]
            results.add(tuple(z[0] for z in gaps.values()))
            smallest.extend(
                Fraction(pair[1]) for z in timings.values() for pair in z.values()
            )
            experiments.append(
                {"ports": taps, "returns": timings, "twice_gap_bounds": gaps}
            )
        assert (1, 1) in results and (-3, -3) in results
    assert len(experiments) == 12
    return {
        "manifest_sha256": data["manifest_sha256"],
        "registration_sha256": digest(src.FILE),
        "minimum_leading_magnitude": str(min(smallest)),
        "experiments": experiments,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
