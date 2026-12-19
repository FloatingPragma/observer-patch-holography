"""Read the marked clocks only from the sealed records of the controlled triplets."""

import json
from functools import cache
import numpy as np
from scipy.linalg import expm

from ....chime import ports
from ....unison_spindle import law as spindle
from ....unison_weave.law import PLUS
from ...clock_past.certify import check, mates
from . import run

ARM = ((-1, -1), (-1, 1), (1, -1), (1, 1))
RATES = (1.0, 0.0, 0.8)
TOL = 1e-11


@cache
def geometry():
    _, mesh, edges, ids, orientation = run.release.chart()
    matrix = np.zeros((3, mesh.corners))
    for corners, seams, rev in mesh.rings:
        for v, es, r in zip(corners, seams, rev, strict=True):
            for j, e in enumerate(ids):
                if e in es:
                    k = list(es).index(e)
                    matrix[j, v] = orientation[j] * (2 if r[k] else -2) / len(es)
    check(
        np.allclose(matrix.sum(0), 0) and np.count_nonzero(matrix) == 6,
        "ring orientations",
    )
    return mesh, edges, ids, orientation, matrix


@cache
def turn(rate, independent):
    if independent:
        return expm(-1j * rate * np.pi / 6 * spindle.G)
    if rate == 1:
        return spindle.STEP
    return (
        spindle.BASIS * np.exp(-1j * rate * spindle.THETA * spindle.FREQUENCIES)
    ) @ spindle.BASIS.conj().T


def positive(labels, angles, rate, independent=False):
    """Home 12's incident reports alone, given its unchanged hand lineage."""
    mesh, edges, *_ = geometry()
    v = PLUS.copy()
    for t, row in enumerate(labels):
        v = turn(rate if t == 2 else 1.0, independent) @ v
        for peer, z in zip(row, angles[t], strict=True):
            idx = edges[min(12, peer), max(12, peer)]
            port = mesh.port[idx]
            if independent:
                pulse = expm(1j * z * ports.H[port])
            else:
                pulse = ports.pulse(port, z)
            v = pulse @ v
    return float(abs(np.vdot(PLUS, v)) ** 2)


def measures(setting, records):
    _, q, s = setting
    info, tape, sign = records
    mesh, edges, ids, orientation, kick = geometry()
    n = info["passes"]
    check(n == 3 and info["stop_flags"] == [3, 3, 3, 0], "unexpected stopping")
    w = (
        run.s.reader.sphere._codes(info)
        .reshape(80, n, 3)
        .transpose(1, 0, 2)
        .astype(int)
    )
    a = tape["lab"]
    mates(a, w, sign)
    loads = np.ones(80, int)
    loads[[0, 4, 12, 13]] += [-s, s, q, -q]
    np.testing.assert_array_equal(w[0, :, 0] // 27, loads)
    check(a[0, 0, 0] == 4 and a[0, 4, 0] == 0, "source order")
    np.testing.assert_array_equal(a[2, 15], [13, 12, 14])
    np.testing.assert_array_equal(a[2, 12], [15, 8, 16])
    check(a[2, 13, 0] == 15, "reserve order")
    old, peer, after = w // 27, w // 9 % 3, w // 3 % 3
    changed = {
        (t + 1, i, a[t, i, j]): after[t, i, j] - old[t, i, j]
        for t, i, j in zip(*np.where(old != after), strict=True)
    }
    moves = {(3, 13, 15): q, (3, 15, 13): -q, (3, 12, 15): -q, (3, 15, 12): q}
    if s:
        moves.update({(1, 0, 4): s, (1, 4, 0): -s})
    check(changed == moves, "gain history")
    check(
        (old[2, 12, 0] + peer[2, 12, 0] == 2) and np.all(after[2, :, -1] == 1),
        "cancellation",
    )
    check(np.all(sign[:2, 12] == 0) and abs(sign[2, 12]) == 1, "reset or absent sign")
    z = (tape["lo"] - tape["hi"]) / np.sqrt(12)
    check(np.max(abs(z[0])) < 1e-6, "pulse window")
    angles = np.array(
        [
            [z[t, edges[min(12, j), max(12, j)]] * (1 if 12 < j else -1) for j in row]
            for t, row in enumerate(a[:, 12])
        ]
    )
    probs = np.array([positive(a[:, 12], angles, r) for r in RATES])
    second = np.array([positive(a[:, 12], angles, r, True) for r in RATES])
    rate = tape["rate"][1]
    return dict(
        words=w[:, 12],
        lab=a[:, 12],
        angles=angles,
        prob=probs,
        error=float(np.max(abs(probs - second))),
        source=float(tape["close"][0, edges[0, 4]]),
        first=tape["close"][0, ids],
        close=orientation * tape["close"][1, ids],
        loop=kick @ ((2 * rate[:, 1] - 3 * rate[:, 3]) / 5),
        sign=int(sign[2, 12]),
        rank=int(np.count_nonzero(sign[:2]) + np.count_nonzero(sign[2, :13])),
    )


def discrimination(p, r, y):
    """Enumerate the mathematical sampling distribution, no generated measurements."""
    check(
        len(p) == len(r) == len(y) == 16
        and min(p.min(), r.min()) > 0
        and max(p.max(), r.max()) < 1,
        "power input",
    )
    patterns = (np.arange(2 ** len(p))[:, None] >> np.arange(len(p))) & 1

    def weights(rate):
        return np.prod(np.where(patterns, rate, 1 - rate), axis=1)

    good, alt = weights(p), weights(r)
    check(abs(good.sum() - 1) < TOL and abs(alt.sum() - 1) < TOL, "mass")
    observed = int(np.dot(y > 0, 2 ** np.arange(len(p))))
    likelihood = np.log(good / alt)
    order = np.argsort(-likelihood)
    cdf = np.cumsum(alt[order])
    # Include likelihood ties in the upper tail and reject whole groups only.
    scores = -likelihood[order]
    right = np.searchsorted(scores, scores + 1e-12, side="right")
    tails = cdf[right - 1]
    reject = order[tails <= 0.025]
    return dict(
        log_lr=float(likelihood[observed]),
        tail=float(alt[likelihood >= likelihood[observed] - 1e-12].sum()),
        size=float(alt[reject].sum()),
        power=float(good[reject].sum()),
        expected_log_lr=float(good @ likelihood),
        mean_abs_shift=float(np.mean(abs(p - r))),
        max_abs_shift=float(max(abs(p - r))),
    )


def report(root=run.VIEW):
    data = {setting: measures(setting, records) for setting, records in run.load(root)}
    err = {
        name: 0.0
        for name in ["energy", "first", "closing", "angles", "probability", "matrices"]
    }

    def observe(name, v):
        err[name] = max(err[name], float(np.max(abs(v))))

    shifts = []
    all_rows = []
    chosen = []
    for i, seed in enumerate(run.SEEDS):
        charge, src = ARM[i % 4]
        for q in (-1, 1):
            minus, blank, plus = triple = [data[seed, q, s] for s in (-1, 0, 1)]
            observe(
                "energy",
                (
                    (plus["source"] ** 2 + minus["source"] ** 2) / 2
                    - blank["source"] ** 2
                    - 1
                )
                / 12,
            )
            for s, d in enumerate(triple, -1):
                np.testing.assert_array_equal(d["lab"], blank["lab"])
                np.testing.assert_array_equal(d["words"], blank["words"])
                observe("angles", d["angles"] - blank["angles"])
                observe("matrices", d["error"])
                observe("probability", d["prob"] - blank["prob"])
                observe("first", d["first"] - blank["first"])
                change = d["close"] - blank["close"]
                observe("closing", change - (d["loop"] - blank["loop"]))
                if s:
                    shifts.append(abs(change[:2]))
                    check(
                        np.min(abs(change[:2])) > 0.1 and abs(change[2]) < TOL,
                        "local source response",
                    )
            check([d["rank"] for d in triple] == [3, 1, 3], "hand ranks")
            all_rows.append(
                dict(
                    seed=seed,
                    q=q,
                    signs=[d["sign"] for d in triple],
                    rank=[d["rank"] for d in triple],
                    probability=blank["prob"].tolist(),
                )
            )
            if q == charge:
                chosen.append(
                    (triple[1 + src]["prob"], triple[1 + src]["sign"], blank["sign"])
                )
    check(max(err.values()) < TOL, "matched prediction")
    p, y, control = map(np.array, zip(*chosen, strict=True))
    return dict(
        manifest=run.s.digest(root / "manifest.json"),
        spheres=len(data),
        source_shift=[float(np.min(shifts)), float(np.max(shifts))],
        errors=err,
        rates=list(RATES),
        positive=int(sum(y > 0)),
        expected=float(p[:, 0].sum()),
        blank_positive=int(sum(control > 0)),
        different_signs=int(sum(y != control)),
        rivals={
            str(r): discrimination(p[:, 0], p[:, i], y)
            for i, r in enumerate(RATES)
            if i
        },
        triples=all_rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), allow_nan=False, indent=1))
