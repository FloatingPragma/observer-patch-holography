"""Reflection from recorded turns, independent comparisons and an odd normal response."""

import argparse
import json

import numpy as np

from . import experiment as e
from . import read, waiting

SEED = 202612171615
N = 2**44


def programmes():
    reg, _ = e.c.setup()
    assert reg["manifest"] == read.receipt()["manifest"]
    path = e.c.path
    phase = e.c.phase
    launch = path.prepare(0)
    book = []
    for code in phase.codes()[:2]:
        w = phase.word(code)
        pair = (w, phase.reverse(w[::-1]))
        u, v = map(phase.raw, pair)
        c = np.vdot(u.conj(), v) / 8
        e.c.CHECK(abs(c), 1)
        e.c.CHECK(v, c * u.conj())
        book.extend(pair)
    at = np.array([phase.raw(w) @ launch for w in book]).T
    rev = np.array([phase.raw(w[::-1])[0] for w in book])
    pair = np.mean([abs(rev @ x @ at) ** 2 for x in e.middle()], axis=0)
    y = np.sum(abs(phase.raw(path.analyze("Y")) @ at)[:4] ** 2, axis=0)
    return pair, y


def hit(d):
    assert 0.03 < d < 0.2
    # Probability of a local trigger before or together with the tally return.
    total, term = 0.0, d
    for j in range(1, 1537):
        total += term
        term *= (1 - d) * (2 * j - 1) / (2 * j)
    return total


def run():
    rng = np.random.default_rng(SEED)
    matrix, y = programmes()

    def sample(p):
        return int(rng.binomial(N, round(float(p), 13)))

    origins = [sample(p) for p in y]
    comparisons = []
    for h in (0.0, 0.5, 1.0):
        u = np.array([1 + h, 1 - h, 0, 0]) / 2
        for sign in (1, -1) if h else (1,):
            v = np.array([0, 0, 1 + sign * h, 1 - sign * h]) / 2
            ii, ij, jj = u @ matrix @ u, u @ matrix @ v, v @ matrix @ v
            anc = hit(ii) * hit(jj)
            trials = [
                waiting.tally(rng, q, 0.5 * q * ij, (1 + q * q) * anc / 4, N)
                for q in (1.0, 0.5)
            ]
            comparisons.append(
                {
                    "h": h,
                    "sign": sign,
                    "returns": list(map(sample, (ii, ij, jj))),
                    "trials": trials,
                }
            )
    return {
        "manifest": read.receipt()["manifest"],
        "seed": SEED,
        "trials": N,
        "Y": origins,
        "comparisons": comparisons,
    }


def interval(record, k):
    return np.array(waiting.estimate(record["trials"][k], N, 16)["scalar"])


def analyse(table):
    assert table["manifest"] == read.receipt()["manifest"]
    signs = 2 * np.array([read.box(N, n) for n in table["Y"]]) - 1
    assert min(signs[0, 0], signs[2, 0]) > 0
    results = []
    plane, *rest = table["comparisons"]
    for k in (0, 1):
        q = 0.5**k
        ii, ij, jj = np.array([read.box(N, n) for n in plane["returns"]])
        predicted = 1 / (8 * ij[::-1] - 4 * np.sqrt(ii * jj) * (q + 1 / q))
        row = {
            "service": k,
            "surface": predicted.tolist(),
            "measured": interval(plane, k).tolist(),
            "normal": (predicted**2).tolist(),
            "offsets": [],
        }
        for a, b in [rest[:2], rest[2:]]:
            h = a["h"]
            plus, minus = interval(a, k), interval(b, k)
            half = (plus - minus[::-1]) / (2 * h * h * signs[0, ::-1] * signs[2, ::-1])
            x = h * signs[0]
            y = h * signs[2]
            # No tilted returns enter this prediction. ii,jj,ij are the
            # in-plane receiver comparisons. x,y are signed settings.
            norm1 = 8 * ii - x[::-1] ** 2
            norm2 = 8 * jj - y[::-1] ** 2
            assert min(norm1[0], norm2[0]) > 0
            m = 8 * ij - np.sqrt(norm1[::-1] * norm2[::-1]) * (q + 1 / q) / 2
            common = x * y
            forward = 1 / (m - common[::-1])[::-1]
            back = 1 / (m + common)[::-1]
            row["offsets"].append(
                {
                    "h": h,
                    "odd": half.tolist(),
                    "product": (plus * minus).tolist(),
                    "plane_prediction": (forward * back).tolist(),
                    "predicted": [forward.tolist(), back.tolist()],
                    "observed": [plus.tolist(), minus.tolist()],
                }
            )
        results.append(row)
    return results


if __name__ == "__main__":
    cmd = argparse.ArgumentParser()
    cmd.add_argument("--write", action="store_true")
    record = run()
    p = e.HERE / "plane.json"
    if cmd.parse_args().write:
        p.write_text(json.dumps(record, separators=(",", ":")) + "\n")
    else:
        assert json.loads(p.read_text()) == record
    for row in analyse(record):
        print(row)
