"""Measure the cost of selecting an incoming field with either cloud of ten stocks."""

from collections import Counter
from functools import cache

import numpy as np

from ..free_records.box import DEN, cli, prefix
from ..free_records.release import graph
from ..free_records.split import EXAMPLES
from ..tie_code.study import patterns
from .bands import first, sector
from .labels import choices


@cache
def relative(n):
    # Hopping alone depends only on number of stocks and vacancies.
    mat, f, pos = sector(n, EXAMPLES[1])
    kinetic = mat(0).toarray() - np.diag(np.sum(f**2, axis=1) / DEN)
    return kinetic, np.diff(pos, axis=1, append=n)


def read(n, word):
    k, lengths = relative(n)
    f = np.asarray(prefix(word)[1:])
    out = {}
    for h in range(int(-max(f)), int(1 - min(f))):
        costs = lengths @ ((f + h) ** 2) / DEN
        H = k + np.diag(costs)
        if n == 10:
            value = float(H[0, 0])
        else:
            e, u = np.linalg.eigh(H)
            assert np.linalg.norm(H @ u[:, 0] - e[0] * u[:, 0]) < 1e-11
            value = float(e[0])
        out[h] = value
    return out


def scan(net, n):
    curves = []
    counts = []
    samples = []
    for p in [0, 1]:
        weighted = []
        best = 0
        tie = 0
        hist = Counter()
        for w, a in patterns(p).items():
            full = w + (4 + p,)
            data = read(n, full)
            weighted.append((full, a * a, data))
            low = min(data.values())
            best += low * a * a
            shifts = [h for h, e in data.items() if abs(e - low) <= 1e-9]
            if len(shifts) > 1:
                tie += a * a
            hist[str(shifts)] += a * a
            if w == EXAMPLES[p][:9]:
                opt = choices(full, None)
                samples.append(
                    dict(
                        flux=shifts,
                        minimum=round(low, 10),
                        at_zero=round(data[0], 10),
                        no_flux_names=sorted([kind, j] for kind, j in opt),
                    )
                )
        # Outside a word's minimizing interval the potential increases pointwise.
        # Compute the common curve over the union of all such intervals below.
        counts.append(
            dict(
                cheapest=round(best / 162, 10),
                tie_weight=tie,
                shifts=dict(sorted(hist.items())),
            )
        )
        curves.append(weighted)
    lo = min(min(d) for row in curves for _, _, d in row)
    hi = max(max(d) for row in curves for _, _, d in row)
    k, lengths = relative(n)

    def price(w, d, h):
        if h in d:
            return d[h]
        f = np.asarray(prefix(w)[1:])
        return float(np.linalg.eigvalsh(k + np.diag(lengths @ ((f + h) ** 2) / DEN))[0])

    readings = [
        [sum(v * price(w, d, h) for w, v, d in row) / 162 for row in curves]
        for h in range(lo, hi + 1)
    ]
    total = np.sum(readings, axis=1)
    shared = [i + lo for i, v in enumerate(total) if abs(v - min(total)) < 1e-9]
    return dict(
        owners=first(net, n),
        classes=counts,
        examples=samples,
        shared=shared,
        prices={
            str(i + lo): [round(v, 10) for v in line] for i, line in enumerate(readings)
        },
    )


def run(mounted=False):
    head, net = graph(mounted)
    return dict(source=head, boxes=[scan(net, n) for n in [10, 11, 12]])


if __name__ == "__main__":
    cli(run, __file__)
