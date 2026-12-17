"""Predict other complete clock histograms from short returns to one receiver.

Formal power series are truncated at the last known coefficient.
Zeros before the leading coefficient are restored on comparison.
No clock alignment, wiring or launch location between hits is used.
"""

import json
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import pairwise, permutations
from math import exp

from . import blind_flight as blind
from .registration import HERE, digest

END = blind.END


def leading(line):
    return next(k for k, x in enumerate(line) if x)


def cycles():
    for n in (2, 3, 4):
        for p in permutations(END, n):
            yield "".join(p) + p[0]


def rotations(path):
    p = path[:-1]
    return [p[k:] + p[: k + 1] for k in range(len(p))]


@dataclass(frozen=True)
class Series:
    first: int
    values: tuple

    @classmethod
    def read(cls, row):
        a = tuple(map(F, row))
        n = leading(a)
        return cls(n, a[n:])

    def __mul__(self, other):
        n = min(len(self.values), len(other.values))
        a, b = self.values, other.values
        return Series(
            self.first + other.first,
            tuple(sum(a[h] * b[k - h] for h in range(k + 1)) for k in range(n)),
        )

    def __truediv__(self, other):
        n = min(len(self.values), len(other.values))
        a, b = self.values, other.values
        c = []
        for k in range(n):
            c.append((a[k] - sum(c[h] * b[k - h] for h in range(k))) / b[0])
        return Series(self.first - other.first, tuple(c))


def read():
    d = json.loads(blind.SOURCE.read_bytes())
    s = json.loads((HERE / "meeting_source.json").read_bytes())
    assert d["registration_sha256"] == digest(HERE / "meeting_source.json")
    assert list(d["sites"].values()) == s["fork"]
    for k in ("release", "run", "manifest_sha256", "seed"):
        assert d[k] == s[k]
    return d


def calibration(tapes, o):
    return {
        k: Series.read(v) for k, v in tapes[o]["probability"].items() if len(k) <= 4
    }


def directed(h, o):
    # The series for i -> j multiplied by the quotient of o -> i and o -> j.
    # These extra factors cancel exactly around every closed sequence.
    edge = {}
    for i, j in permutations(END, 2):
        if i == o:
            v = h[o + j + o]
            edge[i, j] = v / v
        elif j == o:
            edge[i, j] = h[o + i + o]
        else:
            edge[i, j] = h[o + i + j + o] / h[o + j + o]
    return edge


def predicted(edge, path):
    v = edge[tuple(path[:2])]
    for a, b in pairwise(path[1:]):
        v = v * edge[a, b]
    return v


def check_series(tapes, edge, omit=()):
    n = 0
    first = {}
    for path in cycles():
        if path in omit:
            continue
        v = predicted(edge, path)
        t = Series.read(tapes[path[0]]["probability"][path])
        assert v.first == t.first
        size = min(len(v.values), len(t.values))
        assert t.values[:size] == v.values[:size]
        n += size + t.first
        first[path] = [v.first, str(v.values[0]), v.first + size - 1]
    return {"coefficients": n, "words": len(first), "front_probability_last": first}


def trials(tapes, shots):
    # These finite-count tests use no predicted amplitudes in the inverse.
    # The miss bound is evaluated under the specified generating law.
    rows = {}
    risk = 0
    for o in END:
        short = calibration(tapes, o)
        samples = tapes[o]["counts"]
        assert sum(sum(x) for x in samples.values()) + tapes[o]["other_count"] == shots
        for key, series in short.items():
            obs = leading(samples[key])
            rows[key] = [obs, samples[key][obs]]
            assert obs == series.first
            risk += exp(-shots * float(series.values[0]))
    return {"missing_any_front_at_most": risk, "short_word_counts": rows}


def run():
    raw = read()
    out = {
        "word_sha256": digest(blind.SOURCE),
        "manifest_sha256": raw["manifest_sha256"],
    }
    tapes = raw["by_clock"]
    out["from_counts"] = trials(tapes, raw["repeats_per_source"])
    results = {}
    for o in END:
        h = calibration(tapes, o)
        assert len(h) == 9
        omit = {w for p in h for w in rotations(p)}
        results[o] = check_series(tapes, directed(h, o), omit)
    out["single_clock"] = results
    f = HERE / "blind_flight.json"
    guess = json.loads(f.read_text())
    assert guess["word_sha256"] == out["word_sha256"]
    out["name_forecast_sha256"] = digest(f)
    assert all(len(v["allowed"]) == 1 for v in guess["readers"].values())
    keys = {v["allowed"][0] for v in guess["readers"].values()}
    (key,) = keys
    table = blind.forecast(key, raw["source_visits"])
    edges = {(i, j): Series.read(table[i][j]) for i, j in permutations(END, 2)}
    out["next_name_only"] = check_series(tapes, edges)
    assert out["next_name_only"]["coefficients"] == 60 * (raw["source_visits"] + 1)
    for path, measured in raw["all_contacts_measured"].items():
        v = Series.read(measured)
        c = Series.read(tapes["A"]["probability"][path])
        assert v.first == c.first and v.values[0] == c.values[0]
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
