"""Use home 0's close to forecast onward transmission before comparing deliveries."""

from collections import defaultdict
from io import BytesIO
import json
from zipfile import ZipFile

import numpy as np

from ..source_release import read as field
from . import source_run as lab, read

r = lab.r
check = read.check
EPS = 1e-10


def packets(view=lab.VIEW):
    meta = json.loads((view / "manifest.json").read_bytes())
    check(
        list(meta["cases"]) == list(lab.BOOK)
        and all(meta[k] == v for k, v in lab.pin().items() if k != "numpy"),
        "design",
    )
    with ZipFile(view / "recordings.zip") as data:
        check(data.namelist() == [k + ".npz" for k in lab.BOOK], "inventory")
        for key, setting in lab.BOOK.items():
            row = meta["cases"][key]
            seals = row["seals"]
            raw = data.read(key + ".npz")
            check(
                tuple(row["setting"]) == setting
                and row["strict"] == 1 + abs(setting[-1])
                and row["controlled"] < row["writes"]
                and [a["receiver"] for a in seals] == [0, 79, 6, 8, 12]
                and len({a["active_sha256"] for a in seals}) == 1
                and all(a["last_repair"] == row["writes"] < a["seal"] for a in seals)
                and r.s.sha256(raw).hexdigest() == row["file"]
                and len(row["full"]) == 64,
                "identity",
            )
            with np.load(BytesIO(raw)) as z:
                yield key, setting, row, dict(z)


def predict(lo, hi, close, q):
    """Input in port order 16,3,4 at 0 from write 2 alone."""
    mag = abs(lo - hi)
    check(mag[0] != mag[1], "tied challenge")
    slot = int(mag[0] < mag[1])
    gap = float(q * close[slot] - 0.5)
    check(abs(gap) > EPS, "unresolved contact order")
    return 1 - 2 * slot, int(gap > 0), gap


def audit(setting, row, a):
    seed, band, q, s = setting
    c, n = row["controlled"], row["writes"]
    mesh, ids, _, _, ends = r.chart()
    x, guess, margin = predict(a["lo"][1, 0], a["hi"][1, 0], a["close"][1, ends[0]], q)
    sends, tail = read.sender(read.inputs(a, 0, c), 11)
    check(len(sends) == 1 and tail is None, "missing answer")
    y = sends[0]
    check(y["x"] == x and y["start"] == 3 and y["stop"] == c <= 14, "deadline")
    (b,) = read.responder(read.inputs(a, 1, c))
    check(
        b["x"] == x
        and b["send"] == b["receive"] + 2
        and b["retries"] == y["retries"] == 0,
        "response",
    )
    steps = read.verify(a, n, c, (seed, q, "guard"), source=s)
    check(steps[0] == abs(s) and steps[1] == 0 and steps[2:].sum() == 11, "moves")
    lab1 = a["lab"][0]
    check(lab1[8, 0] == 12 and lab1[12, 0] == 8, "source first")
    check(a["word"][0, 8, 0] == (1 - s) * 27 + (1 + s) * 9 + 4, "source transfer")
    u, v = (16, 12) if x == 1 else (3, 2)
    (second,) = a["word"][2, u, a["lab"][2, u] == v]
    check(second in (40, 40 + 28 * q), "unexpected neighbour")
    actual = int(second != 40)
    check(actual == guess == int(steps[2] > 1), "onward prediction")
    if band != "ambient":
        check(np.max(abs(a["first"][0] - a["first"][1])) < 1e-6 * np.sqrt(12), "angle")
        if x == 1:
            check(actual == int(q * s == 1 if band == "low" else q * s != -1), "narrow")
    trace = a["rate"][1, 0].reshape(2, 2)
    stats = dict(
        x=x, gap=margin, onward=actual, receipt=b["receive"], duration=y["duration"]
    )
    return (
        stats,
        trace[:, 0] + 1j * trace[:, 1],
        a["close"][1, ids[0, [16, 4, 3]]],
        a["close"][0, ids[8, 12]],
    )


def compare(triple, q):
    (m, rm, cm, em), (z, rz, cz, ez), (p, rp, cp, ep) = triple
    check(m["x"] == z["x"] == p["x"], "changed request")
    if z["x"] == -1:
        check(m["onward"] == z["onward"] == p["onward"], "other path")
    expected, close, _ = field.predict(rm, rz, cz, q)
    errors = dict(
        source=abs((em**2 + ep**2 - 2 * ez**2) / 24 - 1 / 12),
        phase=max(abs(expected - rp)),
        closing=max(abs(close - cp)),
        minus=max(abs(cm - cz - field.impulse(rm - rz))),
        plus=max(abs(cp - cz - field.impulse(rp - rz))),
    )
    check(max(errors.values()) < EPS, "field contrast")
    contrasts = {}
    for name in ("onward", "receipt", "duration"):
        signed = q * (p[name] - m[name])
        even = (p[name] + m[name]) / 2 - z[name]
        contrasts[name] = dict(signed=signed, even=even)
    return errors, contrasts


def counts(values):
    return dict(
        decreases=sum(v < 0 for v in values),
        ties=values.count(0),
        increases=sum(v > 0 for v in values),
        mean=sum(values) / len(values),
    )


def aggregate(group):
    return {
        k: {mode: counts([v[k][mode] for v in group]) for mode in ("signed", "even")}
        for k in ("onward", "receipt", "duration")
    }


def report(view=lab.VIEW):
    groups = defaultdict(dict)
    events = {}
    writes = 0
    for key, setting, row, a in packets(view):
        seed, band, q, s = setting
        result = audit(setting, row, a)
        groups[seed, band, q][s] = result
        events[key] = result[0]
        writes += row["writes"]
    contrasts = defaultdict(list)
    worst = defaultdict(float)
    paired = defaultdict(dict)
    for (seed, band, q), group in groups.items():
        errors, diffs = compare([group[s] for s in (-1, 0, 1)], q)
        x = group[0][0]["x"]
        for k, err in errors.items():
            worst[k] = max(worst[k], float(err))
        contrasts[f"{band} X{x:+} q{q:+}"].append(diffs)
        paired[band, x, seed][q] = diffs
    by_seed = defaultdict(list)
    for (band, x, seed), group in paired.items():
        check(set(group) == {-1, 1}, "unpaired sign")
        by_seed[f"{band} X{x:+}"].append(
            {
                k: {m: (v[m] + group[-1][k][m]) / 2 for m in v}
                for k, v in group[1].items()
            }
        )
    return dict(
        histories=len(events),
        writes=writes,
        matched_triples=len(groups),
        absolute_maxima=dict(worst),
        minimum_margin=min(abs(o["gap"]) for o in events.values()),
        by_seed={k: aggregate(v) for k, v in sorted(by_seed.items())},
        by_probe={k: aggregate(v) for k, v in sorted(contrasts.items())},
        observations=events,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
