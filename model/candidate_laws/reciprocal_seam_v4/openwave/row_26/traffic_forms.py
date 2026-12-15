"""Outward traffic across both registered cuts on steady v4 releases."""

from fractions import Fraction
from functools import cache
from math import gcd, lcm
import json
from pathlib import Path

from flint import fmpz_mat, nmod_mat
import numpy as np

from . import joined_probes as j, visible_modes as v, remote_volume as rv

n = v.n
CUTS = ((1,), (2,), (1, 2), (3,), (1, 3), (2, 3), (1, 2, 3))
COS = slice(1, 41, 2)

OUT = Path(__file__).with_suffix(".json")


@cache
def densities():
    # In determinant coordinates for W, a density acts as W rho W^T.
    # Keep the common integer denominators until the last expectation.
    _, (real, imag), scales = j.singlet()

    def flat(blocks):
        return [a.entries() for a in blocks]

    return (fmpz_mat(flat(real)), fmpz_mat(flat(imag)), scales)


@cache
def basis():
    w, flags, rows = v.prepare()
    counts = {
        t: np.sum(flags[[n.LABELS.index(a) for a in t]] == 2, axis=0)[:, 0]
        for t in n.REGIONS
    }
    return w, counts, rows


def paths(region, stops):
    w, counts, rows = basis()
    q = counts[region]

    def branch(h, a, b, k):
        if k > stops[-1]:
            # Integer columns are bounded in norm by 16³ sqrt(216).
            # Contract real and imaginary effects before applying the density.
            idx = q == h[-1]
            x = a[idx]
            y = b[idx]
            m = x.T @ x + y.T @ y
            t = x.T @ y
            yield h, (m, t - t.T)
            return
        a, b = v.integer_step((a, b), rows, 1)
        if k not in stops:
            yield from branch(h, a, b, k + 1)
        else:
            for i in range(4):
                ids = q == i
                if a[ids].any() or b[ids].any():
                    yield from branch(
                        (*h, i), a * ids[:, None], b * ids[:, None], k + 1
                    )

    for initial in range(4):
        yield from branch((initial,), w * (q[:, None] == initial), np.zeros_like(w), 1)


@cache
def tables(region, stops):
    assert 0 < stops[-1] <= 3 and tuple(sorted(set(stops))) == stops
    r, i, d = densities()
    words, effects = zip(*paths(region, stops), strict=True)

    def flat(k):
        return fmpz_mat([pair[k].ravel().tolist() for pair in effects])

    out = flat(0) * r.transpose() + flat(1) * i.transpose()
    den = [int(x) * 256 ** stops[-1] for x in d]
    counts = {}
    currents = {}
    for key, row in zip(words, out.tolist(), strict=True):
        z = np.array([Fraction(int(a), b) for a, b in zip(row, den, strict=True)])
        counts[key] = z
        path = tuple(b - a for a, b in zip(key[:-1], key[1:], strict=True))
        currents[path] = currents.get(path, 0) + z
    assert np.array_equal(sum(counts.values()), [1] + [0] * 41)
    return counts, currents


def fresh(regions=n.REGIONS, last=3):
    return {(t, m): tables(t, m) for t in regions for m in CUTS if m[-1] <= last}


def scores(data):
    """Means of last occupancy and of the last inward and outward changes.
    A prefix uses its own run. All outcome bins count, including zero."""
    pos = []
    neg = []
    nmean = []
    step = []
    for (_, m), (counts, flux) in data.items():
        nmean.append(sum(path[-1] * z for path, z in counts.items()))
        step.append(m[-1] - (m[-2] if len(m) > 1 else 0) == 1)
        pos.append(sum(max(0, p[-1]) * z for p, z in flux.items()))
        neg.append(sum(max(0, -p[-1]) * z for p, z in flux.items()))
    p, q = np.array(pos), np.array(neg)
    return np.array(nmean), p, q, np.array(step)


def records(data, mode):
    rows = []
    for _, flux in data.values():
        pool = {}
        for path, x in flux.items():
            label = tuple(map(abs, path)) if mode == "unsigned" else path
            pool[label] = pool.get(label, 0) + x
        rows.extend(pool.values())
    return np.array(rows)


def integral(x):
    def clear(row):
        s = lcm(*(b.denominator for b in row))
        return [int(v * s) for v in row]

    return fmpz_mat([clear(u) for u in x])


def independent(x):
    y = integral(x)
    # Reduction is used only to certify lower bounds on Q rank.
    return nmod_mat([[int(t) % 101 for t in row] for row in y.tolist()], 101).rank()


def witness(a, switches, direction):
    """An exact sign-normalized probe. Any basis of a's kernel works."""
    kern, dim = integral(a).nullspace()
    assert dim == 2
    u, v = np.array([[int(z) for z in row] for row in kern.tolist()], dtype=object).T[
        :dim
    ]
    w = switches[1] - direction * switches[0]
    x = u * (w @ v) - v * (w @ u)
    common = lcm(*(b.denominator for b in x))
    short = [int(z * common) for z in x]
    unit = gcd(*short)
    x = np.array([z // unit for z in short], dtype=object)
    if switches[0] @ x < 0:
        x = -x
    dial = x / Fraction(sum(map(abs, x)))
    slopes = switches @ dial
    assert (
        (a @ dial == 0).all() and slopes[0] > 0 and slopes[1] == direction * slopes[0]
    )
    return x.tolist(), dial, slopes


def report():
    reg = json.loads(n.OUT.read_bytes())
    assert reg["manifest_sha256"] == n.reg.DIGEST
    j.registration()
    assert tuple(reg["visit_order"]) == n.VISITS
    data = fresh()
    occ, arr, leave, step = scores(data)
    # Global charge 3 among nine singlets leaves mean count one at release.
    assert all(
        np.array_equal(sum(key[0] * x for key, x in counts.items()), [1] + [0] * 41)
        for counts, _ in data.values()
    )
    direct = np.concatenate([occ, arr[step], leave[step]])[:, COS]
    w = j.switches()
    rates = w[:, :40:2]
    assert independent(np.vstack([direct, rates])) == 20
    all_means = np.concatenate([occ, arr, leave])[:, 1:]
    assert integral(all_means).rank() == 26
    assert independent(np.vstack([all_means, w, rv.swap_rates()])) == 30
    controls = {}
    for name, b in (("same", 1), ("opposite", -1), ("G_only", 0)):
        vec, dial, slopes = witness(direct, rates, b)
        response = {}
        for (t, m), (_, flux) in data.items():
            if m not in [(2,), (1, 2), (1, 2, 3)]:
                continue
            # A held prediction, chosen by the event, without its fitted gain.
            response[t + "_" + "".join(map(str, m))] = str(
                sum(x for p, x in flux.items() if sum(p) == 0)[COS] @ dial
            )
        controls[name] = dict(
            integer_direction=vec,
            switch_slopes=list(map(str, slopes)),
            held_no_net_change_slopes=response,
        )
    # Arbitrary changes of all 41 steady dials.
    ranks = {}
    for label in (*n.REGIONS, "both"):
        regns = (label,) if label != "both" else n.REGIONS
        pool = fresh(regns)
        a = records(pool, "unsigned")[:, 1:]
        two = records(fresh(regns, 2), "signed")[:, 1:]
        final = records({k: t for k, t in pool.items() if k[1][-1] == 3}, "signed")[
            :, 1:
        ]
        assert independent(final) == 41
        ranks[label] = dict(
            signed_through_two=integral(two).rank(),
            signed_three=41,
            unsigned_through_three=integral(a).rank(),
        )
    return dict(
        release=reg["release"],
        manifest_sha256=reg["manifest_sha256"],
        holders=reg["holders"],
        visits=n.VISITS,
        observed_counts=[0, 5, 10, 15],
        policies=CUTS,
        order=n.REGIONS,
        reference={
            t + "".join(map(str, m)): [str(x[0]) for x in (occ[k], arr[k], leave[k])]
            for k, (t, m) in enumerate(data)
        },
        mean_order=[
            "final occupancy",
            "positive final change",
            "negative final change magnitude",
        ],
        cosine_direct_rank=integral(direct).rank(),
        all_mean_rank=26,
        normalize="Divide each integer list by its sum of absolute values. Use centred cosines 1 through 20. Absolute dial at most 1/16.",
        controls=controls,
        ranks=ranks,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
