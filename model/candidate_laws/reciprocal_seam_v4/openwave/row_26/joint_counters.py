"""Compare one common number-counter program with separate fresh launches."""

from fractions import Fraction
from functools import cache
from pathlib import Path
import json

from flint import fmpz_mat, fmpq_mat
import numpy as np

from . import nested_screen as n

OUT = Path(__file__).with_suffix(".json")
TIMES = ((5,), (10,), (5, 10))


@cache
def launch():
    w, words, *_ = n.basis()
    counts = np.stack(
        [
            (words[:, [n.LABELS.index(a) for a in triple]] == 2).sum(axis=1)
            for triple in n.REGIONS
        ]
    )
    code = 3 ** np.arange(8, -1, -1)
    rows = []
    for pair in n.VISITS:
        i, j = map(n.LABELS.index, pair)
        swapped = words.copy()
        swapped[:, [i, j]] = words[:, [j, i]]
        rows.append(np.searchsorted(words @ code, swapped @ code))
    # Each product of three determinants is supported on 216 words.
    assert np.all((w * w).sum(0) == 216)
    return w, counts, rows


@cache
def sources():
    w, _, _ = launch()
    gram = w.T @ w
    inv = np.rint(np.linalg.inv(gram) * 360).astype(int)
    assert np.array_equal(gram @ inv, 360 * n.EYE)
    # The reference, normalized identity and 41 directions.
    base, _, d = n.preparation()
    modes = [*range(1, 41), 42]
    selectors = []
    for k, (m, t) in enumerate(zip(base, n.powers(), strict=True)):
        unit = n.EYE.astype(object)
        mats = [m, unit if k == 0 else 0 * unit]
        for j in modes:
            mats.append(42 * t[j] - t[j].trace() * unit)
        selectors.append(fmpz_mat([(x @ inv).ravel().tolist() for x in mats]))
    den = [42 * 360 * d, 42 * 360] + [42**2 * 360 * n.DEN] * 41
    return selectors, den


def blocks(sites):
    _, counts, _ = launch()
    return {
        tuple(row): np.all(counts[list(sites)].T == row, axis=1)
        for row in np.unique(counts[list(sites)].T, axis=0)
    }


def pieces(sites, times):
    w, _, rows = launch()
    groups = blocks(sites)

    def evolve(t, a, b, h):
        while t < times[len(h) - 1]:
            start, end = visits(t), visits(t + 1)
            for idx in (rows * 2)[start:end]:
                a, b = a - b[idx], b + a[idx]
            t += 1
        for label, mask in groups.items():
            if not (a[mask].any() or b[mask].any()):
                continue
            if len(h) < len(times):
                yield from evolve(t, a * mask[:, None], b * mask[:, None], h + (label,))
            else:
                x = a[mask]
                y = b[mask]
                r = x.T @ x + y.T @ y
                i = x.T @ y
                yield h + (label,), (r, i - i.T)

    for label, mask in groups.items():
        yield from evolve(0, w * mask[:, None], np.zeros_like(w), (label,))


def visits(t):
    return 8 * (t // 5) + (0, 1, 2, 4, 6)[t % 5]


def changes(word):
    return tuple(
        tuple(int(b - a) for a, b in zip(one, two, strict=True))
        for one, two in zip(word[:-1], word[1:], strict=True)
    )


@cache
def records(sites, times):
    # Only pool early when a second stop would produce many full histories.
    values = {}
    for word, (r, i) in pieces(sites, times):
        key = changes(word) if len(times) > 1 else word
        if key not in values:
            values[key] = (r, i)
        else:
            x, y = values[key]
            values[key] = (r + x, i + y)
    (u, v), den = sources()
    raw = [
        fmpz_mat([item[k].ravel().tolist() for item in values.values()])
        for k in range(2)
    ]
    rows = (raw[0] * u.transpose() + raw[1] * v.transpose()).tolist()
    scale = 2 ** visits(times[-1])
    table = {
        key: np.array(
            [Fraction(int(val), scale * div) for val, div in zip(row, den, strict=True)]
        )
        for key, row in zip(values, rows, strict=True)
    }
    assert np.array_equal(sum(table.values()), [1, 1] + [0] * 41)
    if len(times) > 1:
        return table
    grouped = {}
    for word, row in table.items():
        sign = changes(word)
        grouped[sign] = grouped.get(sign, 0) + row
    return table, grouped


def flux(sites, times):
    out = records(sites, times)
    return out[1] if len(times) == 1 else out


def exact(x):
    return fmpq_mat([[str(a) for a in row] for row in x])


def ranks(*tables):
    rows = np.array([v[2:] for table in tables for v in table.values()])
    return len(rows), exact(rows[:, :8:2]).rank(), exact(rows).rank()


def gain(table):
    a = exact([x[2:] for x in table.values()])
    inverse = (a.transpose() * a).inv() * a.transpose()
    assert inverse * a == exact(np.eye(41, dtype=int))
    g = max(sum(map(abs, row)) for row in inverse.tolist())
    return (int(g.p) + int(g.q) - 1) // int(g.q)


def report():
    reg = json.loads(n.OUT.read_text())
    assert reg["manifest_sha256"] == n.reg.DIGEST
    joint = (0, 1)
    raw = {t: records(joint, (t,))[0] for t in (0, 1, 5, 6, 10)}
    readouts = []
    for count in range(4):
        row = raw[0][((0, count), (0, count))]
        readouts.append([row[0], *row[2:10:2]])
    first = exact(np.array(readouts)[:, 1:])
    assert first.rank() == 4
    inverse = first.inv()
    error = max(sum(map(abs, line)) for line in inverse.tolist())
    panels = {}
    for times in TIMES:
        single = [flux((i,), times) for i in range(2)]
        full = flux(joint, times)
        shifts = []
        for i, one in enumerate(single):
            # Uniform mixture on all singlets (column 1).
            x = sum(max(-sum(w[i] for w in k), 0) * row[1] for k, row in full.items())
            y = sum(max(-sum(w[0] for w in k), 0) * row[1] for k, row in one.items())
            shifts.append(x - y)
        panels[str(times)] = dict(
            separate=ranks(*single), joint=ranks(full), extra_net_loss=shifts
        )
    return dict(
        release=reg["release"],
        manifest_sha256=reg["manifest_sha256"],
        holders=reg["holders"],
        order=n.VISITS,
        zero_B_labels=[0, 1, 2, 3],
        blank_and_cosine_coefficients=readouts,
        inverse=[[str(x) for x in row] for row in inverse.tolist()],
        worst_drive_error_gain=str(error),
        full_error_ceilings=dict(
            raw_6=gain(raw[6]), signed_5_10=gain(flux(joint, (5, 10)))
        ),
        rank_order=["number of words", "four cosines", "all stationary directions"],
        raw={str(t): ranks(table) for t, table in raw.items()},
        signed=panels,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
