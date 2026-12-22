"""Compare a sender's return with the complete service readings of the relays."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import binom

from ...receipts import same
from .. import holder_rate
from . import generate as gen

OUT = Path(__file__).with_suffix(".json")
DATA = OUT.with_name("records.json.gz")
PI = gen.P / (gen.P + gen.Q)


def archive(sample, home):
    """Join the two ends of each transfer by their own contact identifiers."""
    tapes = [[] for _ in range(20)]
    moves = [[] for _ in tapes]
    for kind, _, side, homes, versions, _, _, _, outcome in reversed(sample):
        key = kind, tuple(homes), tuple(versions)
        for j, v in zip(homes, versions, strict=True):
            tapes[j].append((v, key))
        if outcome == "transferred":
            moves[homes[side]].append(
                (versions[side], homes[1 - side], versions[1 - side])
            )
    for tape in tapes + moves:
        tape.sort(reverse=True)
    tapes = [[tag for _, tag in reversed(tape)] for tape in tapes]

    def marks(j, a, b):
        assert a < b
        return {tag for tag in tapes[j][a : b - 1] if tag[0] != "reserve"}

    at, arrived = home, 0
    intervals = []
    while moves[at]:
        sent, peer, received = moves[at].pop()
        if at == home:
            launch, legs, service = sent, 1, set()
        else:
            service.update(marks(at, arrived, sent))
            legs += 1
        at, arrived = peer, received
        if at == home:
            emitter = marks(home, launch, arrived)
            shared = emitter & service
            assert shared == {tag for tag in service if home in tag[1]}
            intervals.append(
                [legs, len(emitter - shared), len(service - shared), len(shared)]
            )
    assert not any(moves)
    return intervals


def earlier():
    files = (holder_rate.ARCHIVE, holder_rate.DIRECTION)
    refs = json.loads(holder_rate.RECEIPT.read_text())
    result = {}
    for path, ref in zip(files, (refs, refs["fixed"]), strict=True):
        data = gzip.decompress(path.read_bytes())
        assert sha256(data).hexdigest() == ref["archive"]
        intervals = []
        for home, sample in zip(gen.STARTS, json.loads(data), strict=True):
            intervals.extend(archive(sample, home))
        result[path.name] = [len(intervals), *np.sum(intervals, axis=0).tolist()]
    return result


def reports():
    history = json.loads(gzip.decompress(DATA.read_bytes()))
    mesh = gen.opening(0).mesh
    links = {tuple(sorted(pair)) for pair in mesh.pair}
    for i, run in enumerate(history):
        home = gen.STARTS[i]
        assert (run["home"], run["seed"]) == (home, gen.SEED + i)
        assert len(run["records"]) == gen.RUNS
        for path, sender, rows in run["records"]:
            assert path and len(path) == len(rows) and home not in path
            assert all(
                tuple(sorted(pair)) in links
                for pair in zip([home, *path], [*path, home], strict=True)
            )
            legs = np.array(rows, dtype=int)
            loads, faces, r, x, y, a, b = legs.T
            assert legs.min() >= 0 and (loads >= x).all() and (faces >= y).all()
            assert (a <= x + y).all() and (b <= x + y).all()
            assert (r >= b).all() and (r - b <= loads + faces - x - y).all()
            load, face, ready = sender
            assert load >= x.sum() and face >= y.sum()
            shared = int(x.sum() + y.sum())
            assert 0 <= ready - a.sum() <= load + face - shared
            yield (
                home,
                path,
                ready,
                [
                    1 + len(path),
                    load + face - shared,
                    int(loads.sum() + faces.sum()) - shared,
                    int(ready - a.sum()),
                    int(r.sum() - b.sum()),
                    int((r > b).sum()),
                    shared,
                ],
            )


def labels(a, b, p):
    n = a + b
    tail = 2 * min(binom.cdf(a, n, p), binom.sf(a - 1, n, p))
    return dict(
        home=a,
        relay=b,
        fraction=a / n,
        probability=p,
        reference_99=[int(x) for x in binom.interval(0.99, n, p)],
        two_sided=min(float(tail), 1.0),
    )


def upper(x, y):
    """Largest number of additional registered ticks accepted at the one-sided 1% level."""

    def left(f):
        return float(binom.cdf(x - f, x + y - f, PI))

    if left(0) < 0.01:
        return None
    lo, hi = 0, x + 1
    while hi > lo + 1:
        k = (lo + hi) // 2
        if left(k) >= 0.01:
            lo = k
        else:
            hi = k
    return dict(maximum=lo, at=left(lo), next=left(hi))


def panel(rows):
    transfers, a, b, x, y, cut, shared = rows.sum(axis=0).tolist()
    u = 0.99
    v = 1 + (1 - u) * gen.P / gen.Q
    # Conditional on each observed total of exclusive ready answers.
    variance = np.expm1(
        (rows[:, 3] + rows[:, 4]) * np.log1p((1 - u) ** 2 * gen.P / gen.Q)
    )
    score = u ** rows[:, 3] * v ** rows[:, 4]
    return dict(
        returns=len(rows),
        payments=transfers,
        shared=shared,
        questions=labels(a, b, 0.5),
        ticks=labels(x, y, PI),
        excess_per_payment=(x - y * gen.P / gen.Q) / transfers,
        additional=upper(x, y),
        transform=float(score.mean()),
        conditional_sd=float(np.sqrt(variance.sum()) / len(rows)),
        control=dict(
            removed=cut,
            excess_per_payment=(x - (y - cut) * gen.P / gen.Q) / transfers,
            transform=float((score / v ** rows[:, 5]).mean()),
        ),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    old = earlier()
    _, _, a, b, _ = np.sum(list(old.values()), axis=0).tolist()
    rows = np.array([row for _, _, _, row in reports()])
    assert len(rows) == gen.RUNS * len(gen.STARTS)
    pooled = panel(rows)
    test = labels(*rows.sum(axis=0)[1:3].tolist(), a / (a + b))
    return dict(
        uncompressed_sha256=sha256(gzip.decompress(DATA.read_bytes())).hexdigest(),
        archives=old,
        prior=labels(a, b, 0.5),
        fixed_prior_forecast=test,
        pooled=pooled,
        direct=panel(rows[rows[:, 0] == 2]),
        longer=panel(rows[rows[:, 0] > 2]),
    )


def verify():
    result = collect()
    if not same(result, json.loads(OUT.read_text())):
        raise ValueError("Paired timing comparison changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    elif sys.argv[1:] == ["--replay"]:
        assert __debug__ and gen.fresh() == json.loads(
            gzip.decompress(DATA.read_bytes())
        )
        print("All four streams match")
    else:
        print(json.dumps(verify(), indent=2))
