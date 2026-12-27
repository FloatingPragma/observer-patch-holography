"""Audit one fresh directional response and its next comparison at a peer."""

from collections import Counter
from hashlib import sha256
import json
from math import cos, pi, sqrt, fsum
from multiprocessing import Pool
import sys

from . import law, order, reader, trial


def classify(p, m, b):
    """Signed inputs, first and second verdicts. No flag, route or pulse."""
    if law.turn.janus.aligned(p, m):
        return None
    if law.turn.janus.aligned(b, m):
        angle = -1 if b == m else -2
    else:
        phase = law.turn.phase
        angle = (phase(m, b)-phase(m, p)+2) % 10
    return law.network.side(m, p), angle


def transverse(angle):
    return 0 if angle < 0 else 6/sqrt(5)*cos(pi*angle/5)


def path(near, h, book, r):
    """The author's received inputs, pages and copies from the neighbours."""
    word = book[r][0]
    signed = reader.turn.signed
    for i, p in enumerate(reader.turn.inputs(near, h, book[r][1])):
        m, b = map(signed, word[1+2*i:3+2*i])
        slot = (i-word[0]) % 3
        peer = near[h][slot]
        k = near[peer].index(h)
        reply = signed(book[r+2][1][slot][1+2*k])
        yield p, m, b, reply


def readings(near, h, book):
    for p, m, b, reply in path(near, h, book, 1):
        row = classify(p, m, b)
        if row is None:
            continue
        yield (*row, int(law.turn.janus.aligned(b, reply)), int(reply == law.network.opp[b]))


def delayed(near, h, book):
    """The same oblique axis immediately, or after a certain repeat."""
    for r in range(1, len(book)-2, 2):
        for p, m, b, reply in path(near, h, book, r):
            if law.turn.janus.aligned(p, m) or law.network.side(m, p) != -1:
                continue
            angle = classify(p, m, b)[1]
            if angle in (0, 5):
                yield "immediate", int(angle == 5)
            if angle in (-1, -2):
                yield "own_axis", int(angle == -1)
                # Retain this arm by the requested axis, even on a reversal.
                after = classify(p, m, reply)[1]
                if after in (0, 5):
                    yield "delayed", int(after == 5)


def report(rows):
    for side in (-1, 1):
        outcomes = [r for r in rows if r[0] == side]
        n = sum(r[-1] for r in outcomes)
        yield dict(side=side, count=n,
                   mean=fsum(transverse(r[1])*r[-1] for r in outcomes)/n,
                   axial=sum(r[-1] for r in outcomes if r[1] < 0),
                   reversal=sum(r[-1] for r in outcomes if r[1] == -2),
                   repeats=sum(r[2]*r[-1] for r in outcomes),
                   errors=sum(r[3]*r[-1] for r in outcomes))


def replay(kernel, pool, series):
    digest = sha256()
    counts = Counter()
    repeat = Counter()
    args = [(seed, None) for seed in range(series["first"], series["first"]+series["count"])]
    for line, data in order.verified(kernel, "scatter", args, pool, series["level"]):
        digest.update(line)
        for h, book in enumerate(data["books"]):
            counts.update(readings(data["near"], h, book))
            repeat.update(delayed(data["near"], h, book))
    if digest.hexdigest() != series["digest"]:
        raise ValueError("Different alignment series")
    return dict(level=series["level"], digest=series["digest"],
                repeat={k: [repeat[k, 0], repeat[k, 1]] for k in ("immediate", "own_axis", "delayed")},
                counts=[[*key, value] for key, value in sorted(counts.items())])


if __name__ == "__main__":
    if sys.argv[1] == "--report":
        for row in json.loads((trial.HERE / "sharp.json").read_text()):
            print(row["level"], list(report(row["counts"])), row["repeat"])
    else:
        runs = json.loads((trial.HERE / "alignment.json").read_text())["runs"]
        with Pool(6) as pool:
            result = [replay(sys.argv[1], pool, r) for r in runs if r["rule"] == "scatter"]
        print(json.dumps(result, separators=(",", ":")))
