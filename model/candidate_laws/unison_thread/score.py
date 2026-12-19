"""Forecast each release from both deliveries before attaching the sign."""

import argparse
import json
from math import fsum, log
from pathlib import Path

import numpy as np

from . import audit, reader, run

PAD = 1e-7
CUT = log(10800)
ALTS = ("reset", "dephase", "fair")


def verify(left, right):
    if len(left) != len(right):
        raise ValueError("different release count")
    error = 0.0
    for x, y in zip(left, right, strict=True):
        for k in ("origin", "q", "t", "j", "moves", "ambiguous"):
            if x[k] != y[k]:
                raise ValueError((k, x, y))
        for k in ("p", "reset", "dephase"):
            if not (0 <= x[k] <= 1 and 0 <= y[k] <= 1):
                raise ValueError("invalid probability")
            error = max(error, abs(x[k] - y[k]))
    return error


def extract(key, root, stop, native):
    info, readings, hands, seals = run.receive(key, root=root)
    left = (reader.native if native else reader.forecasts)(info, readings)
    other, tape, answers, pins = run.receive(key, len(info["faces"]) - 1, root=root)
    right = audit.forecasts(other, tape)
    full_error = verify(left, right)
    error_by_time = {}
    for a, b in zip(left, right, strict=True):
        t = a["t"]
        error_by_time[t] = max(error_by_time.get(t, 0), verify([a], [b]))
    left = [r for r in left if r["t"] <= stop]
    err = verify(left, [r for r in right if r["t"] <= stop])
    if info != other or seals != pins or len(right) != 2 * info["strict_repairs"]:
        raise ValueError("different settlements")
    np.testing.assert_array_equal(hands, answers)
    for name, values in readings.items():
        np.testing.assert_array_equal(values, tape[name])
    return dict(
        active=seals[0]["active_sha256"],
        error=err,
        checked=err <= PAD,
        whole_error=full_error,
        failures={str(t): x for t, x in error_by_time.items() if x > PAD},
        writes=info["passes"],
        total_releases=len(right),
        survivors=sum(x != 1 for x in info["final_loads"]),
        reads=int(np.count_nonzero(hands)),
        releases=left,
    ), hands


def attach(data, hands):
    for row in data["releases"]:
        sign = int(hands[row["t"] - 1, row["j"]])
        if abs(sign) != 1:
            raise ValueError("missing release")
        row.update(sign=sign, fair=0.5)


def compare(rows):
    def likelihood(row, key):
        return row[key] if row["sign"] == 1 else 1 - row[key]

    def check(key):
        pairs = [(likelihood(r, "p"), likelihood(r, key)) for r in rows]
        if any(min(p, q) <= PAD for p, q in pairs):
            raise ArithmeticError("need finer probability bounds")
        low = fsum(log((p - PAD) / (q + PAD)) for p, q in pairs)
        high = fsum(log((p + PAD) / (q - PAD)) for p, q in pairs)
        return dict(
            low=low,
            high=high,
            decision="full" if low > CUT else key if high < -CUT else "open",
        )

    return dict(
        n=len(rows),
        plus=sum(r["sign"] == 1 for r in rows),
        expected=fsum(r["p"] for r in rows),
        **{k: check(k) for k in ALTS},
    )


def groups(rows):
    primary = [r for r in rows if r["moves"] >= 2]
    return dict(
        all=compare(primary),
        unambiguous=compare([r for r in primary if not r["ambiguous"]]),
    )


def report(root=run.ROOT, native=False):
    if root.name == "confirm":
        raise ValueError("use the prespecified count and pattern test in confirm.py")
    short = root.name in ("prefix", "phase")
    if native and short:
        raise ValueError("diagnostic only on original starts")
    batch = {
        k: extract(k, root, 22 if short else float("inf"), native)
        for k in run.manifest(root)
    }
    cases = {k: v[0] for k, v in batch.items()}
    passed = all(data["checked"] for data in cases.values())
    for data, hands in batch.values():
        attach(data, hands)
        data["groups"] = groups(data["releases"]) if data["checked"] else None
    result = dict(
        manifest=run.booking.digest(root / "manifest.json"),
        window=22 if short else "all",
        shared_link_diagnostic=native,
        passed=passed,
        padding=PAD,
        cutoff=CUT,
        cases=cases,
        pooled=groups([r for data in cases.values() for r in data["releases"]])
        if passed
        else None,
    )

    if root.name == "phase":
        result.pop("pooled")
        (data,) = cases.values()
        threshold = log(200)
        result["primary"] = dict(cutoff=threshold, decision="failed gate")
        if passed:
            ratio = data["groups"]["all"]["dephase"]
            result["primary"]["decision"] = (
                "full"
                if ratio["low"] > threshold
                else "dephase"
                if ratio["high"] < -threshold
                else "open"
            )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=run.ROOT)
    parser.add_argument("--native", action="store_true")
    args = parser.parse_args()
    print(json.dumps(report(args.root, args.native), indent=1, allow_nan=False))
