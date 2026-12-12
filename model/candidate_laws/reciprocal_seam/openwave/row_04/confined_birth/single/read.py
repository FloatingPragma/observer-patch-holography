"""One absolute seam, no reference arm and no wait label."""

from fractions import Fraction as Q
from itertools import product
import argparse
import json
from pathlib import Path
import subprocess

from ..acquire import FIELD, HERE as BASE, cases, census
from ..measure import aperture
from .meter import instrument, THRESHOLD

HERE = Path(__file__).resolve().parent
RAW = HERE / "traces.json"
OUTPUT = HERE / "result.json"


def decode(a, b, c):
    centre = (9 * a - 11 * b + 9 * c) / 7
    change = max(abs(b - a), abs(c - b))
    return (3 if centre > THRESHOLD else -3 if centre < -THRESHOLD else 0), change > Q(
        1, 22
    )


def launches():
    for row, p, j, w in cases():
        calibration, _ = aperture(row, p, j, w[j])
        keys = list(w)
        words = [dict(zip(keys, z)) for z in product(*[(0, w[i]) for i in keys])]
        actual = words.index({i: p["e"][i] for i in keys})
        yield row, p, j, words, actual, calibration["N"]


def collect():
    head = json.loads((BASE / "records.json").read_bytes())
    assert census.digest(FIELD) == head["engine_sha256"]
    assert (
        census.digest(FIELD.with_name("electric-field.js"))
        == "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6"
    )
    jobs = [
        dict(p=p, j=j, words=words, m=len(row[8]))
        for row, p, j, words, _, _ in launches()
    ]
    out = subprocess.check_output(
        ["node", HERE / "raw.mjs", FIELD], input=json.dumps(jobs).encode()
    )
    return json.loads(out)


def predict(E):
    diffs = [b - a for a, b in zip(E[:4], E[1:5])]
    i = max((1, 2), key=lambda j: abs(diffs[j]))
    if not diffs[i]:
        assert len(set(E)) == 1
        return None
    k = (diffs[i - 1] + diffs[i + 1]) / diffs[i]
    x = E[4]
    for held in E[5:]:
        diffs.append(k * diffs[-1] - diffs[-2])
        x += diffs[-1]
        assert x == held
    return k


def check(trace):
    summary = []
    apertures = {}
    clocks = [0, 0, 0]
    actual_hits = 0
    false = 0
    count = 0
    words_seen = 0
    strict_owners = []
    for (row, p, j, words, actual, N), bank in zip(launches(), trace, strict=True):
        edges = row[8]
        d = edges[j][7]
        strict_owners.extend([edges[j][0], edges[j][3]])
        reports = []
        for mask, (word, series) in enumerate(zip(words, bank, strict=True)):
            E = list(map(Q, series))
            assert len(E) == 17
            decoded = [decode(*E[n : n + 3]) for n in range(len(E) - 2)]
            # Keep labels and the opening out of the reader above.
            k = predict(E)
            t = word[j]
            if k is not None:
                assert k == Q(11, 9)
            clocks[0 if k is None else 1 + int(t != 0)] += 1
            X = sum(edges[i][7] * v for i, v in word.items())
            amp = Q(d * X, 7 * N)
            G = t - amp
            apertures.setdefault(Q(d * d, 7 * N), []).append((G, t))
            assert E[0] == t and E[1] == t - Q(d * X, 9 * N)
            if t:
                assert (
                    G * t > 0 and abs(G) >= Q(12, 7) and Q(3, 7) <= abs(amp) <= Q(9, 7)
                )
            else:
                assert abs(G) <= Q(3, 7)
            assert not X or abs(amp) >= Q(3, 14)
            for a, b, c in zip(E, E[1:], E[2:]):
                assert 9 * a - 11 * b + 9 * c == 7 * G
                assert (
                    81 * ((c - b) ** 2 + (b - a) ** 2) - 99 * (c - b) * (b - a)
                    == 49 * amp**2
                )
            assert set(decoded) == {(t, bool(X))}
            reports.append([t, str(G), str(amp)])
            if mask == actual:
                assert X == row[6]
                actual_hits += int(bool(t))
                false += int(bool(X) and not t)
            count += len(decoded)
            words_seen += 1
        summary.append(
            dict(
                owners=[edges[j][0], edges[j][3]],
                faces=row[:2],
                shot0=actual,
                opening=reports[actual][0],
                oscillates=reports[actual][2] != "0",
                words=reports,
                late=bank[actual][-3:],
            )
        )
    assert len(set(strict_owners)) == 52
    return dict(
        manifest_sha256=census.PIN,
        release=census.RELEASE,
        inputs_sha256=census.digest(BASE / "records.json"),
        traces_sha256=census.digest(RAW),
        words=words_seen,
        meter=instrument(apertures),
        rates=dict(
            flat=clocks[0],
            zero_beat=clocks[1],
            active_beat=clocks[2],
            held=12 * sum(clocks[1:]),
        ),
        windows=count,
        raw_transfers=actual_hits,
        raw_zero_oscillations=false,
        columns=["write", "centre", "oscillating_coefficient"],
        contacts=summary,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    p.add_argument("--collider", action="store_true")
    a = p.parse_args()
    if a.collider:
        data = collect()
        if a.write:
            RAW.write_text(json.dumps(data, indent=2) + "\n")
        assert data == json.loads(RAW.read_bytes())
    result = check(json.loads(RAW.read_bytes()))
    if a.write:
        OUTPUT.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(OUTPUT.read_bytes())
    print({k: v for k, v in result.items() if k != "contacts"})
