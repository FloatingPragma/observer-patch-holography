"""A per-write angular test at the contacts. Use only delivered real loop reports."""

from pathlib import Path
import json
import sys

import numpy as np

from ..optical_response import sky
from . import read, settle

HERE = read.HERE
LABELS = range(198, 203)
SERIES = ("settlements", "bypass", "double")
CUTOFF = 95.0


def extract(release, output):
    """Validate full deliveries, then discard everything except the five local sky cuts."""
    _, _, _, original = read.base(release)
    cases = [("release", release / "spindle" / settle.KEY, original, None)]
    for folder, name in zip(SERIES, ("measurements", "control", "double"), strict=True):
        rows = json.loads((HERE / f"{name}.json").read_bytes())["arms"]
        files = json.loads((output / folder / "manifest.json").read_bytes())["arms"]
        for a in settle.ARMS:
            cases.append((folder + a, output / folder / a, rows[a], files[a]["files"]))
    sample, receipts = {}, {}
    for key, path, row, hashes in cases:
        if hashes and any(
            read.trial_booking.digest(path / f) != d for f, d in hashes.items()
        ):
            raise ValueError("misplaced files")
        log = json.loads((path / "home.json").read_bytes())
        with np.load(path / "pass.npz") as f, np.load(path / "versions.npz") as b:
            raw, book = dict(f), dict(b)
        # All three owners additionally unpack the original release themselves.
        for i in read.OWNERS[:3] if key == "release" else [494]:
            info, signal, signs, receipt = read.observer.delivered(
                log, raw, book, i, corner_bundle=True
            )
            if (
                receipt["active_sha256"] != row["receipts"][0]["active_sha256"]
                or read.contact(info)["contacts"] != row["contacts"]
            ):
                raise ValueError("record mismatch")
            if key == "release":
                receipts[i] = receipt
            elif receipt != row["receipts"][0]:
                raise ValueError("different sender")
            np.testing.assert_array_equal(info["faces"], sky.angular.chart(3)[0])
        sample[key] = signal["rate"][197:202, :][:, :, [0, 2]]
    np.savez_compressed(HERE / "angles.npz", **sample)
    (HERE / "owners.json").write_text(json.dumps(receipts, indent=1) + "\n")


def fit(x):
    U, D, inv, _, _ = sky.calibration(3, True)
    # All 36 projected readings at one label, variance 97/300 in each.
    k = x[:, 0] * (2 / 15) + x[:, 1] * 0.3
    y = k @ U
    c = inv @ y
    residual = float(np.linalg.norm(y - D @ c) ** 2 / sky.angular.VAR)
    # The harmonic basis through degree four has norm 5 at *every* direction.
    # Independent of any angular grid, bound deviation from the constant mode.
    centre = float(c[0])
    width = sum(
        float(np.sqrt(2 * ell + 1) * np.linalg.norm(c[ell * ell : (ell + 1) ** 2]))
        for ell in range(1, 5)
    )
    radius = (
        5
        * float(np.linalg.norm(inv, 2))
        * np.sqrt(sky.angular.VAR * max(0, CUTOFF - residual))
    )
    high = centre + width + radius
    return dict(
        residual=residual,
        mean=centre,
        width=width,
        extra=radius,
        upper=high,
        floor=float(16.41 / np.sqrt(high)) if residual < CUTOFF else None,
    )


def report(path):
    with np.load(path) as raw:
        rows = {
            key: {str(t): fit(x) for t, x in zip(LABELS, raw[key], strict=True)}
            for key in raw
        }
    return dict(
        cutoff=CUTOFF,
        variance=sky.angular.VAR,
        critical_tail=float(sky.chi2.sf(CUTOFF, 36)),
        singular_min=float(
            np.linalg.svd(sky.calibration(3, True)[1], compute_uv=False)[-1]
        ),
        cases=rows,
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        extract(Path(sys.argv[1]), Path(sys.argv[2]))
    result = report(HERE / "angles.npz")
    for key, rows in result["cases"].items():
        print(
            key,
            min(row["floor"] or 0 for row in rows.values()),
            max(row["upper"] for row in rows.values()),
        )
    (HERE / "aperture.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
