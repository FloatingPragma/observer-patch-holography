"""Receiver bounds on every fixed combination of the 63 registered readings."""

from itertools import combinations
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import receiver as r
from ..row_13.reader import SCALE, PREC, probes


def orthogonal():
    # Differences of two orthogonal launch projectors, in the 36-input basis.
    eye = np.eye(36, dtype=np.int64)
    rows = [eye[j] - eye[0] for j in range(1, 6)]
    for k, (i, j) in enumerate(combinations(range(6), 2)):
        for phase in (0, 1):
            rows.append(2 * eye[6 + 2 * k + phase] - eye[i] - eye[j])
    return np.array(rows)


def bound(b, cap):
    # Obtain a scaled candidate numerically, certify with integers alone.
    a = np.rint(np.linalg.pinv(b / PREC) * SCALE).astype(np.int64).astype(object)
    if max(abs(a).sum(axis=1)) > cap * SCALE:
        raise ValueError("Unstable inverse")
    diff = a @ b.astype(object) - PREC * SCALE * np.eye(len(a), dtype=object)
    if max(abs(diff).sum(axis=1)) * 1000 >= PREC * SCALE:
        raise ValueError("Insufficient rank")
    # Each raw mean change can miss by 10^-8. Each contrast costs <=4
    # such errors, even before aggregating the electric columns.
    return 0.999 / cap - 4e-8 * 63


def certify(raw):
    if raw.shape != (72, 63) or raw.dtype != np.int64 or np.max(abs(raw)) > 20 * PREC:
        raise ValueError("Need two complete sets of mean changes")
    b = (orthogonal() @ raw.reshape(2, 36, 63)).reshape(70, 63)
    fixed = np.column_stack((b[:, :11].sum(1), b[:, 11:]))
    return dict(
        free=bound(b, 22000),
        common_electric=bound(fixed, 735),
        common_electric_and_signs_only=bound(fixed[:, :12], 65),
    )


def check_pairs():
    rays = probes()
    p = np.einsum("ai,aj->aij", rays, rays.conj())
    for row in orthogonal():
        a = np.tensordot(row, p, axes=1)
        np.testing.assert_allclose(
            np.linalg.eigvalsh(a), [-1, 0, 0, 0, 0, 1], atol=1e-14
        )
        assert abs(row).sum() <= 4


def read(mounted=False):
    check_pairs()
    path = Path(r.work.__file__).with_suffix(".json")
    raw = path.read_bytes()
    source = json.loads(raw)
    assert r.e.m.source(mounted)[0]["manifest_sha256"] == source["manifest"]
    assert (
        json.loads(Path(r.__file__).with_suffix(".json").read_bytes())["work_sha256"]
        == sha256(raw).hexdigest()
    )
    results = []
    for t, _, v, *_ in r.e.stops(mounted, "release", (12, 20)):
        x = v.reshape(-1, 6)
        directions = [x[:, j : j + 1] for j in range(6)] + [
            x / np.sqrt(6),
            x.sum(axis=1, keepdims=True) / np.sqrt(6),
        ]
        odd = [r.copy_odd(s, s) for s in directions]
        np.testing.assert_allclose(odd, [0.0] * 6 + [5 / 12, 0.0], atol=2e-12, rtol=0)
        results.append(dict(count=t, odd=odd))
    b = certify(np.array(source["changes_times_1e10"], dtype=np.int64))
    return dict(
        source_sha256=sha256(raw).hexdigest(),
        manifest=source["manifest"],
        holders=source["holders"],
        layers=source["layers"],
        stops=results,
        minimum_contrast=b,
    )


if __name__ == "__main__":
    r.e.cli(read, __file__)
