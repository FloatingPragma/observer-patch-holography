"""Three successive comparisons on Fold's public two-tip instrument."""

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import product
from pathlib import Path
import json

from .. import law, play, run
from .source import observe, screens
from .service import X, Y, Z, SIGNS, fixed

OUT = Path(__file__).with_name("boost.json")
PANELS = ((Z, X), (X, Z), (X, X), (Z, Z), (Y, Y))
CLASSES = tuple(product(SIGNS, repeat=3))
N = 4096


def axes(arm):
    r = -1 if arm == "mirror" else 1
    return (Z, (Q(56 * r, 65), 0, Q(-33, 65)), (Q(-1813 * r, 1885), 0, Q(-516, 1885)))


def settings(arm):
    if arm == "control":
        return (X,) * 3
    return ((Q(3, 5), 0, Q(4, 5)),) * 2 + ((Q(585, 1097), 0, Q(928, 1097)),)


def across(n):
    x, _, z = n
    return z, 0, -x


def chart(d, n, answers):
    # The new role's coordinates only depend on this step's public signs.
    a, s, h = answers
    return a * h * law.dot(d, across(n)), a * s * h * d[1], s * law.dot(d, n)


def questions(d, step, ns):
    if step == 0:
        return (), (d,)
    indices = tuple(range(3 * (step - 1), 3 * step))
    return indices, tuple(chart(d, ns[step - 1], signs) for signs in CLASSES)


@lru_cache(maxsize=9)
def programme(arm, terminal):
    plan = []
    ns = axes(arm)
    for i, (n, r) in enumerate(zip(ns, settings(arm), strict=True)):
        receiver = 1 - i % 2
        plan.append(fixed(*law.replace((None, None), receiver, r)))
        for d, other in ((n, Z), (across(n), None)):
            inputs, choices = questions(d, i, ns)
            plan.append(
                (inputs, tuple(law.replace((v, v), receiver, other) for v in choices))
            )
    inputs, choices = questions(terminal, 3, ns)
    plan.append((inputs, tuple((None, d) for d in choices)))
    return tuple(plan)


def classify(signs):
    if len(signs) != 10 or not set(signs) <= set(SIGNS):
        raise ValueError("Ten pulse signs required")
    return tuple(signs[i] * signs[i + 1] for i in (0, 3, 6)), signs[9]


def release(size, seed, arm, opening, terminal, reverse):
    calls = play.play(
        screens()[size], seed, (opening, X), programme(arm, terminal), reverse
    )
    rows = run.pack((law.key, q, hist) for q, hist in calls)
    return classify(observe(rows, size)), sha256(run.encode(rows)).digest()


def batch(args):
    size, i, j, part = args
    start = (450000000 if size == 20 else 460000000) + N * (5 * i + j) + part * 128
    arm = ("ordinary", "mirror", "control")[i]
    digest = sha256()
    cells = [0] * 16
    for seed in range(start, start + 128):
        p = (size, seed, arm, *PANELS[j])
        (q, s), raw = release(*p, size == 80)
        if seed == start:
            assert release(*p, size != 80) == ((q, s), raw)
        cells[2 * CLASSES.index(q) + int(s > 0)] += 1
        digest.update(raw)
    return str(size), i, j, cells, digest.digest()


def collect(workers):
    data = {}
    digests = {}
    tasks = product((20, 80), range(3), range(5), range(N // 128))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for size, i, j, counts, digest in pool.map(batch, tasks):
            if size not in data:
                data[size] = [[[0] * 16 for _ in PANELS] for _ in range(3)]
                digests[size] = sha256()
            for k, v in enumerate(counts):
                data[size][i][j][k] += v
            digests[size].update(digest)
    return {
        size: dict(counts=table, digest=digests[size].hexdigest())
        for size, table in data.items()
    }


def closed(row):
    negative, positive = row[0] + row[-2], row[1] + row[-1]
    return positive + negative, Q(positive - negative, positive + negative)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    if not __debug__:
        raise RuntimeError("Enable replay checks")
    reports = collect(parser.parse_args().workers)
    if OUT.exists():
        assert json.loads(OUT.read_text()) == reports
    else:
        with OUT.open("x") as f:
            print(json.dumps(reports, indent=2), file=f)
    for size, record in reports.items():
        for table in record["counts"]:
            print(size, [(n, round(float(m), 4)) for n, m in map(closed, table)])
