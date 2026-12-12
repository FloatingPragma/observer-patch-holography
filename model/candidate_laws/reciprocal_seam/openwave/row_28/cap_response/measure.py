"""Rebuild the two cap instruments and certify their dipole planes."""

import argparse
import gzip
import json
from pathlib import Path
import sys
from unittest.mock import patch

from ..area_identity import compare as prior
from ..static_cap import replay
from .certify import GRID, SCALE, digit, certify, quotient
import numpy as np

HERE = Path(__file__).resolve().parent
RECORD = HERE / "counters.json.gz"
OUT = HERE / "result.json"
ORIENTATIONS = {"side": (1, 0), "along": (0, 1), "sum": (1, 1), "difference": (1, -1)}


def panel(model, caps, place, s):
    cap = caps.Cap(model, place["centre"], 2 * np.arcsin(np.sqrt(s)))
    f = cap.faces
    a, b = model.vac.A_rows(f), model.vac.B_rows(f)
    x, p = caps.reduced_covariances(a, b, gauge=True)
    area = model.area[f]
    t = replay.disk(area, cap.polar, model.light["c_light"])
    w = digit(area / (2 * np.pi * t))
    r = cap.polar / cap.edge
    taper = np.exp(-0.5 * (r / 0.4) ** 2) * np.maximum(0, 1 - r**2) ** 2
    along = place["tangent"]
    side = np.cross(place["centre"], along)
    U = digit(taper[:, None] * (model.dirs[f] @ np.stack([side, along], axis=1)))
    T = caps.zero_sum_rows(caps._householder(len(f)), np.eye(len(f)))
    rows = {}
    for k, d in ORIENTATIONS.items():
        raw = U @ np.array(d)
        v = digit(T @ (raw / GRID))
        rows[k] = [raw.tolist(), v.tolist()]
    return dict(
        face_ids=f.tolist(),
        corners=int(round(3840 * cap.share)),
        X=digit((x + x.T) / 2).tolist(),
        P=digit((p + p.T) / 2).tolist(),
        weights=w.tolist(),
        probes=rows,
    )


def acquire(archive=None):
    assert replay.sha(replay.OUT) == prior.REFERENCE
    ref = json.loads(replay.OUT.read_bytes())
    wiring, source = replay.wire(archive)
    assert source == ref["archive_sha256"]
    with (
        patch.dict(sys.modules),
        patch.object(sys, "path", [str(replay.LDC), *sys.path]),
    ):
        for m in ref["instruments"]:
            sys.modules.pop(m, None)
        import caps
        import chart
        import screen
        import vacuum

        for m in (caps, chart, screen, vacuum):
            assert replay.sha(Path(m.__file__)) == ref["instruments"][m.__name__]
        cases = {}
        for label, full in (("registered", False), ("full", True)):
            model = screen.screen_model(chart.build(wiring, full=full))
            for place in screen.centres(model)[: 1 if full else 2]:
                for share in (0.2, 0.3):
                    key = f"{label}-{place['name']}-{share}"
                    cases[key] = panel(model, caps, place, share)
    return dict(
        release=replay.RELEASE,
        manifest_sha256=replay.PIN,
        archive_sha256=source,
        grid=GRID,
        cases=cases,
    )


def evaluate(packet):
    assert packet["grid"] == GRID
    result = {}
    for key, d in packet["cases"].items():
        r = {}
        for k, (u, v) in d["probes"].items():
            bounds = certify(d["X"], d["P"], v)
            r[k] = quotient(bounds, d["weights"], u)
        result[key] = dict(corners=d["corners"], responses=r)
    return result


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--archive", type=Path)
    p.add_argument("--create", action="store_true")
    p.add_argument("--receipt-only", action="store_true")
    args = p.parse_args()
    if args.create:
        assert not args.receipt_only
        data = acquire(args.archive)
        blob = gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
        with RECORD.open("xb") as fp:
            fp.write(blob)
    packet = json.loads(gzip.decompress(RECORD.read_bytes()))
    if not args.receipt_only and not args.create:
        data = acquire(args.archive)
        for key, r in data["cases"].items():
            for name in ("X", "P", "weights", "face_ids"):
                err = abs(np.array(r[name]) - packet["cases"][key][name])
                assert np.max(err) <= (0 if name == "face_ids" else 4)
            for name in ORIENTATIONS:
                for a, b in zip(
                    r["probes"][name], packet["cases"][key]["probes"][name], strict=True
                ):
                    assert np.max(abs(np.array(a) - b)) <= 4
    result = dict(
        counters_sha256=replay.sha(RECORD), response_grid=SCALE, cases=evaluate(packet)
    )
    if args.create:
        with OUT.open("x") as fp:
            json.dump(result, fp, indent=2)
            fp.write("\n")
    assert result == json.loads(OUT.read_bytes())
    for key, row in result["cases"].items():
        q = np.sqrt(1 - row["corners"] / 3840)
        print(key, round(q, 6), row["responses"])


if __name__ == "__main__":
    main()
