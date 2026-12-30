"""Read three calibrated work distances using direct grants and independent component grants."""

import gzip
import json
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
transfer = run_path(str(HERE / "transfer.py"))
guard = transfer["base"]
cold = transfer["cold"]
pairs = ("WC", "TC", "WT")


def acquire(cases):
    engine = run_path(str(HERE / "acquire.py"))
    prior = cold["prior"]["r"]["load"](HERE.parents[1] / "books.json.gz")
    out = {}
    for key, c in cases.items():
        anchor = transfer["mounts"].get(key, ("R", 33360993))
        m = engine["Mount"](key != "eight", "pulse", prior, attachment=anchor)
        _, ready, _ = m.trial(m.start, "".join(m.sites), commission=True)
        out[key] = {}
        for label in "CT":
            if label not in c["shots"]:
                out[key][label], _, _ = m.trial(ready, label)
    return out


def distances(columns):
    return tuple(
        columns[i][i] + columns[j][j] - columns[i][j] - columns[j][i] for i, j in pairs
    )


def component_ruler(measured):
    # D-B equals T-C plus the local balance column at J. Its extra turn
    # occurs at J alone, outside all three receiving pairs below.
    wc = guard["subtract"](measured["U"], measured["B"])
    tc = guard["subtract"](measured["D"], measured["B"])
    wt = guard["subtract"](wc, tc)
    return tuple(v[i] - v[j] for v, (i, j) in zip((wc, tc, wt), pairs, strict=True))


def check(cases, new):
    assert set(cases) == set(new)
    names = cases["eight"]["sites"]
    by_site = {u: k for k, u in names.items()}
    shared = {
        k: [by_site[v] for v in cold["chart"](u) if v in by_site]
        for k, u in names.items()
    }
    for key, c in cases.items():
        hand = {int(u): h for u, h in c["doors"].items()}
        ready = cold["decode"](c, c["setup"], hand, commissioning=True)
        shots = {**c["shots"], **new[key]}
        assert set(new[key]) == set("CT") - set(c["shots"])

        def read(label):
            row = shots[label]
            if label in "WCT":
                assert row["recipe"] == label
            local = {k: bytes.fromhex(row["books"][str(u)]) for k, u in names.items()}
            pooled = transfer["observe"](local, row["repetitions"])
            verified = cold["decode"](c, row, ready)
            assert all(pooled[k] == verified[k] for k in names)
            return pooled

        raw = {k: read(k) for k in ("W", "C", "T", "B", "U", "D")}
        native = distances(raw)
        assert native == component_ruler(raw) and min(native) > 0
        if key == "eight":
            baseline = raw["W"]
            original = native
            assert original == (
                Fraction(603, 1040),
                Fraction(843, 1040),
                Fraction(21, 26),
            )
        anchor, gain = transfer["calibrate"](shared, baseline, raw["W"])
        restored = {k: transfer["restore"](t, anchor, gain) for k, t in raw.items()}
        assert distances(restored) == component_ruler(restored) == original
        if key != "eight":
            assert native != original
        print(key, "work ruler W-C, T-C, W-T", *native, "; restored", *original)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--acquire"]):
        raise SystemExit("Enable assertions; --acquire repeats the C and T standards.")
    old = guard["archive"](HERE / "books.json.gz")
    changed = guard["archive"](HERE / "transfer.json.gz")
    cases = {
        "eight": old["eight"],
        "R": old["nine"],
        "K": changed["K"],
        "W": changed["W"],
    }
    path = HERE / "ruler.json.gz"
    if sys.argv[1:]:
        raw = json.dumps(acquire(cases), sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] == ["--record"]:
            with path.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(path.read_bytes())
    check(cases, guard["archive"](path))
