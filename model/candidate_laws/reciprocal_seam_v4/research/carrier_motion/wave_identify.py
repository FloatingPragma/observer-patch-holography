"""Read the two delayed-booking tests. No sweep phases enter decoding."""

import json

import numpy as np

from . import home_atlas, home_return
from . import wave_map as wm
from .home_clock import LOCAL
from .registration import HERE, digest


def read(table, bin_number):
    ok = [k for k, v in table.items() if abs(v - bin_number) <= 3]
    if not ok or len({k[:2] for k in ok}) != 1:
        raise ValueError("Unresolved passage")
    return ok[0] if len(ok) == 1 else ok[0][:2] + "?"


def instrument(bank, q, table):
    p = np.zeros((2, 9, 9))
    tags = []
    for row in bank:
        k = read(table, row[q])
        i, j = map(LOCAL.index, k[:2])
        p[int(k[2]) - 3, j, i] += row[2] * 18 / wm.N
        tags.append(k)
    assert len(set(tags)) == len(tags) and sum(v[2] for v in bank) == wm.N
    return p, tags


def match_at_home(records, maps):
    # Use the one-sweep support to align the original home instruments
    # with each field receiver. Reserve the second sweep.
    comparisons = []
    for lab in records["receivers"].values():
        _, _, f, proof = home_return.reconstruct(lab)
        p = abs(f) ** 2
        idx, _, _ = home_atlas.identify(maps, {"transfer": p})
        e = proof["return_bound"]
        assert e < 1e-5
        pick = np.ix_(idx, idx)
        comparisons.append(
            (
                {
                    "single": p[pick],
                    "double": (abs(f @ f) ** 2)[pick],
                    "monitored": (p @ p)[pick],
                },
                e,
            )
        )
    return comparisons


def make():
    files = [
        HERE / (x + ".json")
        for x in (
            "wave_map",
            "wave_tests",
            "wave_protocol",
            "wave_stops",
            "home_replies",
        )
    ]
    maps, opened, design, stops, home = [json.loads(p.read_bytes()) for p in files]
    assert design["sources"] == {p.name: digest(p) for p in files[:2]}
    assert stops["design"] == digest(files[2]) and stops["trials"] == wm.N
    assert len({r["manifest_sha256"] for r in (maps, opened, design, stops, home)}) == 1
    join = str.maketrans(LOCAL, maps["agreement"]["match"])
    reports = {}
    pairs = {}
    for q, t in enumerate("AB"):
        tests = {}
        for m, rec in stops["tests"].items():
            table = design["plans"][m]["tables"][t]
            keys = [read(table, row[q]) for row in rec["reports"]]
            tr = str.maketrans(LOCAL, opened["checks"][t]["names"])
            missing = 0
            worst = 0
            for k, truth, row in zip(keys, rec["opened"], rec["reports"], strict=True):
                s = k.translate(tr)
                assert s[:2] == truth[:2]
                if k[-1] == "?":
                    assert m == "4" and s[:2] == "YY"
                    missing += 1
                else:
                    assert s == truth
                worst = max(worst, abs(table[k[:2] + truth[-1]] - row[q]))
            tests[m] = {
                "correct_pairs": len(keys),
                "identified_age": len(keys) - missing,
                "max_bin_error": worst,
            }
        table = design["plans"]["6"]["tables"][t]
        p = {}
        names = {}
        err = {}
        forecasts = match_at_home(home, maps["receivers"][t])
        for tag, bank in stops["anonymous"].items():
            p[tag], names[tag] = instrument(bank, q, table)
            diffs = []
            for pred, e in forecasts:
                gap = abs(p[tag] - pred[tag]).max()
                assert gap < 18 * wm.EPS + (1 + e) ** 4 - 1
                diffs.append(gap)
            err[tag] = max(diffs)
        pairs[t] = names
        contrast = p["double"] - p["monitored"]
        reports[t] = {
            "calibrated_checks": tests,
            "home_error": err,
            "positive_pairs": {k: int((v[0] > 0).sum()) for k, v in p.items()},
            "double_contrast_by_delay": abs(contrast).max(axis=(1, 2)).tolist(),
            "age_gap": max(abs(v[0] - v[1]).max() for v in p.values()),
        }
    for tag, values in pairs["A"].items():
        assert [s.translate(join) for s in values] == pairs["B"][tag]
    return {
        "manifest_sha256": stops["manifest_sha256"],
        "inputs": {p.name: digest(p) for p in files},
        "receivers": reports,
        "paired_reports": sum(len(s) for s in pairs["A"].values()),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
