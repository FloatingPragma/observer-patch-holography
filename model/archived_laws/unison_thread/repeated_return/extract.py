"""Verify receipts, compute conditional forecasts, then attach the four signs."""

from pathlib import Path
import json
import sys
import numpy as np

from ...chime import sphere
from ...unison_weave.law import setup
from .. import law, run
from ..ranging import duration, packet
from . import read

CASES = read.HERE / "counts.json"
digest = packet.archive.digest


def selected(key):
    report = json.loads(CASES.read_bytes())
    if report["plan"] != digest(read.HERE / "PLAN.md") or report["packet"] != digest(
        packet.VIEW / "hashes.json"
    ):
        raise ValueError("changed census")
    rows, stages, data = read.rows(key)
    summary = dict(stages=stages, **read.summary(rows))
    if json.loads(json.dumps(summary)) != report["starts"][key]:
        raise ValueError("changed panel")
    matched = set()
    for route, x, y in summary["matched"]:
        q, d, r, s, u, _, _ = x
        Q, D, R, S, U, _, _ = y
        if q == Q and r - d == R - D and u - s == U - S and s - r != S - R:
            for trip in (x, y):
                matched.add((*route, *trip[:5]))
    return rows, matched, data


def timing(tag, role):
    a, m, b, q, d, r, s, u = tag
    if role == "A":
        return [b, a, m], d, u
    if role == "M":
        return [a, m, b], r, s
    raise ValueError("unknown hand")


def marker(tag, role, lab):
    route, begin, end = timing(tag, role)
    _, x, y = route
    slots = [lab[end - 1, i].tolist().index(j) for i, j in ((x, y), (y, x))]
    return dict(
        stations=route, reset=begin, answer=end, slots=slots, tag=tag, role=role
    )


def inputs(row, lab, delta, address, ports):
    _, x, y = row["stations"]
    pulses = []
    for t in range(row["reset"], row["answer"]):
        for j in lab[t, x]:
            edge = address[x, j]
            pulse = float((1 if x < j else -1) * delta[t, edge] / np.sqrt(12))
            pulses.append([int(ports[edge]), pulse])
            if t + 1 == row["answer"] and j == y:
                break
    return pulses


def export_one(root, key):
    rows, matched, (words, peers, address) = selected(key)
    case = packet.archive.cases()[key]
    dest = root / key
    if case["files"] != {f: digest(dest / f) for f in run.booking.FILES}:
        raise ValueError("archive changed")
    log = json.loads((dest / "home.json").read_bytes())
    with np.load(dest / "pass.npz") as t, np.load(dest / "versions.npz") as b:
        tape, book = dict(t), dict(b)
    law.audit(log, tape, book)
    seals = []
    for h in (0, 1279):
        info, raw, ans, receipt = law.deliver(log, tape, book, h)
        if (
            "seed" in info
            or receipt != case["seals"][len(seals)]
            or receipt["receiver"] != h
        ):
            raise ValueError("missing receiver")
        seals.append(receipt)
        np.testing.assert_array_equal(raw["lab"], peers)
        np.testing.assert_array_equal(
            sphere._codes(info), words.transpose(1, 0, 2).reshape(1280, -1)
        )
        if h == 0:
            delta = raw["lo"] - raw["hi"]
            signs = ans.copy()
        else:
            np.testing.assert_array_equal(delta, raw["lo"] - raw["hi"])
            np.testing.assert_array_equal(signs, ans)
        del raw, ans
    del log, tape, book
    print(key, "two receipts", len(rows), file=sys.stderr, flush=True)
    if read.EARLY != duration.END:
        raise ValueError("different window")
    early = [
        marker(tag, role, peers)
        for tag, _ in rows
        if tag[-1] <= read.EARLY
        for role in ("A", "M")
    ]
    forecasts = duration.forecast(info, delta, words, peers, address, early)
    checked = {}
    for r in forecasts:
        if (
            not np.isfinite(r["uniform"])
            or max(r["error"], r["uniform"]) > duration.PAD
        ):
            raise ArithmeticError("unstable early link")
        checked[r["tag"], r["role"]] = {
            k: r[k][:3] for k in ("nominal", "real", "imag")
        } | dict(uniform=r["uniform"])
    axes = setup(info)[-1]
    out = []
    for tag, delays in rows:
        a, m, b, q, d, r, s, u = tag
        item = {"tag": tag, "delays": delays}
        for role in ("A", "M"):
            row = marker(tag, role, peers)
            result = {}
            if u <= read.EARLY:
                result.update(checked.pop((tag, role)))
            if tag in matched:
                result["pulses"] = inputs(row, peers, delta, address, axes)
            _, x, y = row["stations"]
            values = [
                int(signs[w - 1, h]) for h, w in ((x, row["reset"]), (y, row["answer"]))
            ]
            if any(abs(v) != 1 for v in values):
                raise ValueError("missing disclosure")
            item[role] = dict(signs=values, **result)
        out.append(item)
    if checked:
        raise ValueError("unmatched forecasts")
    return dict(receipts=seals, rows=out)


def export(root):
    manifest = digest(root / "manifest.json")
    if manifest != packet.pins()["manifest"]:
        raise ValueError("wrong manifest")
    return dict(
        manifest=manifest,
        census=digest(CASES),
        starts={key: export_one(root, key) for key in packet.keys()},
    )


if __name__ == "__main__":
    print(json.dumps(export(Path(sys.argv[1])), allow_nan=False, separators=(",", ":")))
