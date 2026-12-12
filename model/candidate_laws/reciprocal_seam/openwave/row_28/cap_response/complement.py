"""Joint check from independently accessible cap and complement contrasts."""

import argparse
from decimal import Decimal as D, localcontext
import gzip
import json
import sys
from pathlib import Path
from unittest.mock import patch

from .measure import HERE, RECORD, replay
from .certify import GRID, digit, product, quotient
import numpy as np
import scipy.linalg as la

OUT = HERE / "complement.json"


def kernel(s):
    h = (1 - s * s).sqrt()
    return 1 / (4 * h * ((1 + h) / s).ln())


def validate(r, maxarea):
    # Upper bound the squared symplectic eigenvalues by an induced norm.
    x, p = [np.array(r[k], dtype=object) for k in ("X", "P")]
    n = len(x)
    upper = max(abs(x @ p).sum(axis=1)) + n * (
        max(abs(x).sum(axis=1)) + max(abs(p).sum(axis=1)) + n
    )
    assert 2 * upper < GRID**2
    assert maxarea > 0


def squared_upper(x):
    return int(sum((abs(x.astype(object)) + 1) ** 2))


def observe(model, caps, r):
    faces = np.array(r["face_ids"])
    other = np.setdiff1d(np.arange(len(model.area)), faces)
    check = int(np.ceil(max(model.area)))
    validate(r, check)

    def contrast(f):
        return caps.zero_sum_rows(caps._householder(len(f)), model.vac.A_rows(f))

    a, b = contrast(faces), contrast(other)
    A, B, C = a @ a.T / 2, b @ b.T / 2, a @ b.T / 2
    assert np.max(abs(digit(A) - r["X"])) <= 5
    L, M = map(np.linalg.cholesky, (A, B))
    ll = la.solve_triangular(L, np.eye(len(L)), lower=True)
    mm = la.solve_triangular(M, np.eye(len(M)), lower=True)
    U, s, Vt = la.svd(ll @ C @ mm.T, full_matrices=False)
    # Only choose the trial settings here. The bounds below permit them
    # to be arbitrary. Every setting is rounded before measurement.
    keep = s > 1e-11
    S = digit(s[keep])
    v = digit(ll.T @ U[:, keep])
    w = digit(mm.T @ Vt.T[:, keep])
    V, W, ss = [t.astype(float) / GRID for t in (v, w, S)]
    # Read each residual as covariance against the indicated joint contrast.
    da = digit(C @ W - A @ (V * ss))
    db = digit(C.T @ V - B @ (W * ss))
    residual = [
        squared_upper(i) + squared_upper(j) for i, j in zip(da.T, db.T, strict=True)
    ]
    gram = digit(V.T @ A @ V) - GRID * np.eye(len(S), dtype=np.int64)
    probes = {}
    for k, (_, u) in r["probes"].items():
        # Exact contraction of the digitized profile with the trial vectors.
        vu = v.T.astype(object) @ np.asarray(u, dtype=object)
        amplitude = digit(V.T @ (np.asarray(u) / GRID))
        miss = digit(np.asarray(u) / GRID - A @ (V @ (amplitude / GRID)))
        probes[k] = dict(
            projection=vu.tolist(),
            amplitude=amplitude.tolist(),
            tail2=squared_upper(miss),
        )
    return dict(
        maxarea=check,
        gram_error=int(np.max(abs(gram))) + 1,
        frequency=S.tolist(),
        residual2=residual,
        probes=probes,
    )


def certificate(settings, probe):
    with localcontext() as ctx:
        ctx.prec = 65
        a = np.array(probe["amplitude"], dtype=object)
        root = D(6 * settings["maxarea"]).sqrt()
        gap = root * D(probe["tail2"]).sqrt() / GRID
        main = cost = D(0)
        err = D(settings["gram_error"]) / GRID
        for j, (raw, rr, vu) in enumerate(
            zip(
                settings["frequency"],
                settings["residual2"],
                probe["projection"],
                strict=True,
            )
        ):
            freq = D(raw) / GRID
            assert 0 < freq < D("0.7072")
            f = kernel(freq)
            x = D(a[j]) / GRID
            # Current trial plus twice all later trials.
            y = a[j:].copy()
            y[1:] *= 2
            one = D(sum(abs(y))) / GRID
            dest = (product(y, y) + err * one**2).sqrt() + 2 * gap
            main += f * x * (2 * D(vu) / D(GRID**2) - x)
            cost += abs(f * x) * err * (2 * D(sum(abs(a))) / GRID + one)
            cost += 3 * root * D(rr).sqrt() / GRID / freq * abs(x) * dest
        return max(D(0), main - cost), main + cost + gap * gap / 2


def evaluate(data, packet):
    result = {}
    for label, settings in data.items():
        r = packet["cases"][label + "-pentagon-0.2"]
        validate(r, settings["maxarea"])
        result[label] = {
            k: quotient(certificate(settings, d), r["weights"], r["probes"][k][0])
            for k, d in settings["probes"].items()
        }
    return result


def acquire(packet):
    ref = json.loads(replay.OUT.read_bytes())
    graph, _ = replay.wire(None)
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
        data = {}
        for label in ("registered", "full"):
            model = screen.screen_model(chart.build(graph, full=label == "full"))
            r = packet["cases"][label + "-pentagon-0.2"]
            data[label] = observe(model, caps, r)
    return data


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--create", action="store_true")
    p.add_argument("--receipt-only", action="store_true")
    args = p.parse_args()
    packet = json.loads(gzip.decompress(RECORD.read_bytes()))
    if args.create:
        assert not args.receipt_only
        data = acquire(packet)
        out = dict(
            counters_sha256=replay.sha(RECORD),
            measurements=data,
            intervals=evaluate(data, packet),
        )
        with OUT.open("x") as fp:
            json.dump(out, fp, indent=1)
            fp.write("\n")
    out = json.loads(OUT.read_bytes())
    assert out["counters_sha256"] == replay.sha(RECORD)
    result = evaluate(out["measurements"], packet)
    assert result == out["intervals"]
    if not args.receipt_only and not args.create:
        assert evaluate(acquire(packet), packet) == result
    print(result)


if __name__ == "__main__":
    main()
