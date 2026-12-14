"""Move the four-member stock pattern on the two matching quiet L4 templates."""

import argparse
from itertools import permutations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import transfer as t

OUT = Path(__file__).with_suffix(".json")
CASES = [
    ([4182, 4188, 4313, 4183, 4177, 4191], [21, 35, 44, 36, 45], 9, 1416),
    ([4655, 4653, 4654, 4652, 4650, 4645], [17, 24, 26, 43, 25], 8, 1540),
]
ORDER = list(permutations((1, 2, 3)))


def prepare(ranks):
    ix = sorted(range(5), key=ranks.__getitem__)
    s = t.Sector(
        [t.EDGES[i] for i in ix],
        dict(enumerate((5, 1, 2, 3, 0, 0))),
        [t.INITIAL[i] for i in ix],
    )
    assert not any(s.exterior) and s.layers == ((0, 1), (2,), (3,), (4,))
    give = [s.words.index((5, *v, 0, 0)) for v in ORDER]
    take = [s.words.index((v[0], 5, 0, 0, *v[1:])) for v in ORDER]
    f = np.array(s.fluxes)[:, np.argsort(ix)]
    u = [expm(-1j * s._generator(layer)) for layer in s.layers]
    return s, give, take, f, u


def combine(a, b, angle):
    """Effects on all six orderings, phase on the higher face value."""
    m = a + np.exp(1j * angle) * b
    return m.conj().T @ m


def rates(h):
    eye = np.eye(6)
    sym = np.ones(6) / np.sqrt(6)
    alt = sym * np.array([1, -1, -1, 1, 1, -1])
    least, most = np.linalg.eigvalsh(h)[[0, -1]]
    return t.ints([np.real(x @ (h @ x)) for x in [eye[0], sym, alt]] + [least, most])


def local(s, f, mid, take, u, stop):
    """A single unused-link question, with both results kept."""
    bit = f[:, 2] > 0 if stop == 9 else f[:, 4] < 0
    yes = bit[:, None] * mid
    no = mid - yes
    effect = yes.conj().T @ yes
    assert np.linalg.norm(effect - effect[0, 0] * np.eye(6)) < 1e-12
    # This filter commutes with both generators on either side of the stop.
    for index in (3, 0):
        assert not np.any(s._generator(s.layers[index])[bit, :][:, ~bit])
    visits = []
    for count in range(4, stop + 1):
        j = count % 4
        h = s._generator(s.layers[j])

        def cost(x):
            return x.conj().T @ h @ x

        blank = cost(yes + no)
        marked = cost(yes) + cost(no)
        visits.append(
            dict(
                stop=count,
                blank=rates(blank),
                marked=rates(marked),
                contrast=rates(marked - blank),
            )
        )
        if count < stop:
            yes = u[j] @ yes
            no = u[j] @ no

    def hit(x):
        return x[take].conj().T @ x[take]

    return dict(
        yes=rates(effect),
        visits=visits,
        marked_arrival=rates(hit(yes) + hit(no)),
        inverted_arrival=rates(hit(no - yes)),
    )


def one(chart, sites, ranks, stop, face):
    s, give, take, f, u = prepare(ranks)
    coeff = t.projections(chart, sites)
    charge = f @ np.array(list(coeff.values())).T
    silent = np.flatnonzero(~charge.any(axis=1))
    assert np.array_equal(silent, sorted(give + take))
    k = f @ coeff[str(face)]
    v = np.eye(len(s.words))[:, give]
    steps = []
    for j in range(stop + 1):
        p = abs(v[:, 0]) ** 2
        steps.append(
            t.ints(
                [
                    sum(p[give]),
                    sum(p[take]),
                    sum(p[silent]),
                    p @ np.sum(f * f, axis=1),
                    p @ (k * k),
                ]
            )
        )
        if j < stop:
            assert np.max(abs(v[take])) < 1e-12
        if j == 4:
            mid = v.copy()
        if j < stop:
            v = u[j % 4] @ v
    last = np.eye(len(f))[take]
    for j in reversed(range(4, stop)):
        last = last @ u[j % 4]
    terms = {}
    for level in np.unique(k):
        m = last @ ((k == level)[:, None] * mid)
        if np.linalg.norm(m) > 1e-12:
            terms[int(level)] = m
    a, b = terms.values()
    assert np.linalg.norm(a + b - v[take]) < 1e-12
    records = []
    for key, m in terms.items():
        contributing = np.flatnonzero(
            (k == key)
            & (np.linalg.norm(last, axis=0) * np.linalg.norm(mid, axis=1) > 1e-12)
        )
        writes = np.unique(f[contributing], axis=0)
        assert len(writes) == 1
        records.append(
            dict(
                value=key,
                field=writes[0].tolist(),
                amplitude=t.ints(np.stack([m[:, 0].real, m[:, 0].imag], axis=1)),
                recorded_and_arrived=rates(m.conj().T @ m),
            )
        )
    return dict(
        sites=sites,
        ranks=ranks,
        arrival=stop,
        faces=coeff,
        sensor=face,
        unused_link=local(s, f, mid, take, u, stop),
        steps=steps,
        answers=records,
        read=rates(a.conj().T @ a + b.conj().T @ b),
        phases=[rates(combine(a, b, i * np.pi / 4)) for i in range(8)],
    )


def read():
    chart = t.source.sphere_chart("level4", "registered", *t.source.archive(4))
    ref = json.loads(t.OUT.read_text())
    return dict(
        **{
            k: ref[k]
            for k in (
                "release",
                "level",
                "seed",
                "manifest_sha256",
                "archive_sha256",
                "edges",
                "initial",
                "unit",
            )
        },
        steps=[*ref["columns"][:-1], "sensor_square"],
        rate_columns=["ordered", "symmetric", "alternating", "min", "max"],
        order=ORDER,
        cases=[one(chart, *case) for case in CASES],
        rest_energy=None,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    record = json.dumps(read(), indent=2) + "\n"
    if args.write:
        OUT.write_text(record)
    assert record == OUT.read_text()
