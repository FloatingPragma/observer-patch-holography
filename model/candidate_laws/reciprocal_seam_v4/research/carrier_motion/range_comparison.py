"""Leave one station out on two actual records. No chart is read.

The optional external archive is CC BY 4.0, Tang, Zhang, Wang, Lian &
Zhang, 2025. doi:10.6084/m9.figshare.28121846.v1. We read only the
raw frames and direct exports in the first test. A separate diagnostic
uses station and reference positions.
"""

import io
import json
from argparse import ArgumentParser
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.io import loadmat

from .registration import HERE, digest

SHA = "c681273c7a7fdda12aaee8c3c8c62c30a4f48f58071fe8eb06e5323c49e151d0"
LAYOUT = ("climb", "straight", "circle", "disperse")
ECHO = HERE / "strand_range.json"


def raw(z, key):
    return loadmat(io.BytesIO(z.read(key + ".mat")))[key.split("/")[-1]]


def frame(z, layout, point, channel):
    prefix = f"Raw_data/Environment{LAYOUT.index(layout) // 2}/Flying_{layout}/Flying_point{point}/"
    stream = raw(z, prefix + f"Original_data/data_hex_orgin_ch{channel}")
    data = bytes(int(byte, 16) for byte in stream)
    if len(data) != 896 or data[0] != 85 or data[-1] != 238:
        raise ValueError(f"Invalid frame {prefix} on {channel}")
    ranges = np.array(
        [
            np.frombuffer(data, dtype="<u2", count=8, offset=13 + 27 * j)
            for j in range(7)
        ]
    ).T
    export = raw(z, prefix + f"Distance_Anchor_Label/Dis_anchor_label_ch{channel}")
    np.testing.assert_array_equal(ranges, export)
    return ranges


def load_radio(file):
    assert digest(file) == SHA
    with ZipFile(file) as z:
        return {
            layout: np.array(
                [[frame(z, layout, t, c) for t in range(1, 31)] for c in range(2, 6)]
            )
            for layout in LAYOUT
        }


def basis(train):
    # SVD of doubly centred squares. No targets from the held columns.
    mean = train.mean(axis=1)
    C = train - mean[:, None]
    U, s, _ = np.linalg.svd(C - C.mean(axis=0), full_matrices=False)
    return mean, U, s


def hide(mean, U, test, d, rows):
    # Intercept absorbs the unknown squared norm at this stop.
    B = np.column_stack([np.ones(len(mean)), U[:, :d]])
    observed = []
    predicted = []
    for i in rows:
        keep = np.arange(len(B)) != i
        coeff = np.linalg.lstsq(B[keep], (test - mean[:, None])[keep], rcond=None)[0]
        observed.append(test[i])
        predicted.append(B[i] @ coeff + mean[i])
    return np.array(observed), np.array(predicted)


def compare(train, test, pairs=False):
    a, U, sv = basis(train)
    scale = np.sqrt(np.mean(train**2))
    rows = np.arange(1, len(train), 2) if pairs else np.arange(len(train))
    out = []
    for d in [2, 3, 4]:
        actual, pred = hide(a, U, test, d, rows)
        ok = (
            ~np.eye(len(rows), dtype=bool)
            if pairs
            else np.ones(actual.shape, dtype=bool)
        )
        err = (pred - actual)[ok] / scale
        out.append(
            {
                "d": d,
                "count": int(ok.sum()),
                "normalized_mse": float(np.mean(err**2)),
                "normalized_rmse": float(np.sqrt(np.mean(err**2))),
                "negative": int((pred[ok] < 0).sum()),
                "max_error": float(np.max(abs(err))),
            }
        )
    return {
        "calibration_columns": train.shape[1],
        "held_columns": test.shape[1],
        "centred_singular_ratios": (sv / sv[0]).tolist(),
        "errors": out,
    }


def series(T):
    D = T.astype(float)
    complete = ((D > 0) & (D < 65535)).all(axis=1)
    A = [
        D[start::2].transpose(1, 0, 2)[:, complete[start::2]] ** 2 for start in range(2)
    ]
    return {
        "missing_codes": int(((D == 0) | (D == 65535)).sum()),
        "incomplete_columns": int((~complete).sum()),
        **compare(*A),
    }


def residuals(x, y):
    # x from measured ranges and independent calibration, y the comparison.
    # No use of the reference points to choose a frame or rescale the result.
    e = np.sqrt(np.mean(np.sum((x - y) ** 2, axis=-1)))
    centre = y.reshape(-1, 3)
    plane = np.linalg.svd(centre - centre.mean(0), compute_uv=False)[-1] / np.sqrt(
        len(centre)
    )
    return {
        "positions": len(centre),
        "rms": float(e),
        "best_plane_rms": float(plane),
        "rms_to_plane": float(e / plane),
        "reference_rms_budget": float((plane - e) / 2),
    }


def projection(low, high, length):
    return (low - high + length**2) / (2 * length)


def target(z, layout):
    # As in Get_Position_true.m, convert target points to station units.
    prefix = f"Environment{LAYOUT.index(layout) // 2}"
    base = raw(z, prefix + "/Anchors").astype(float).T
    points = np.stack(
        [
            raw(z, prefix + f"/Flying_path/Flying_{layout}/Position_UAV{j}").T
            for j in range(1, 8)
        ],
        axis=1,
    )
    return base, points * 100


def diagnostics(file, layout, V):
    # Post hoc control after the blind score. All arrangements retained.
    with ZipFile(file) as z:
        base, targets = target(z, layout)
    d = V.astype(float) ** 2
    expected = np.linalg.norm(
        targets[:, :, None, :] - base[None, None, :, :], axis=-1
    ).transpose(0, 2, 1)
    control = series(expected)
    axes = []
    points = []
    for i, length in enumerate(np.ptp(base, axis=0)):
        peers = [
            (j, k)
            for j, q in enumerate(base)
            for k, u in enumerate(base)
            if np.array_equal(u - q, np.eye(3)[i] * length)
        ]
        assert len(peers) == 4
        l, r = np.array(peers).T
        v = projection(d[:, :, l, :], d[:, :, r, :], length)
        x = np.median(v, axis=2)
        points.append(x)
        w = v[:, 1::2]
        held = np.stack(
            [np.median(np.delete(w, c, axis=2), axis=2) for c in range(4)], axis=2
        )
        null = np.median(v[:, ::2], axis=(1, 2, 3))[:, None, None, None]
        axes.append(
            {
                "length": float(length),
                "station_pairs": peers,
                "held_pair_mae": float(np.mean(abs(w - held))),
                "constant_mae": float(np.mean(abs(w - null))),
                "axis_reference_median_error": float(
                    np.median(abs(x[:, 1::2] - targets[1::2, :, i]))
                ),
            }
        )
    positions = np.stack(points, axis=-1)[:, 1::2]
    return {
        "record_units": "cm according to Get_Position_true.m",
        "reference_only_check": control,
        "axes": axes,
        "raw_median_range_discrepancy": float(np.median(abs(V - expected))),
        "four_channel_mean": residuals(positions.mean(0), targets[1::2]),
        "by_channel": [residuals(row, targets[1::2]) for row in positions],
    }


def material(reference):
    # Compute along each reference edge from its range difference only.
    from . import birth_track as pilot
    from . import strand_range as r

    x = pilot.pilot_frame()
    out = {}
    for key, ids in [("A", r.A), ("E", r.E)]:
        D = (
            np.array(reference["charts"][key]["squares"])
            / reference["squared_range_digits"]
        )
        # Independent origin, lengths and directions from the four material
        # references. Reserve the other six material points for scoring.
        start, *other = ids
        held = np.array(sorted(set(range(10)) - set(ids)))
        arms = x[other] - x[start]
        lengths = np.linalg.norm(arms, axis=-1)
        values = projection(D[start, held, None], D[np.ix_(held, other)], lengths)
        estimates = x[start] + np.linalg.solve(arms / lengths[:, None], values.T).T
        out[key] = residuals(estimates, x[held])
    return out


def report(file):
    radio = load_radio(file)
    physical = {
        layout: {str(i): series(batch) for i, batch in enumerate(raw, 2)}
        for layout, raw in radio.items()
    }
    reference = json.loads(ECHO.read_bytes())
    model = {}
    for home, row in reference["charts"].items():
        model[home] = {}
        for kind in ["squares", "without_internal_echoes"]:
            D = np.array(row[kind]) / reference["squared_range_digits"]
            model[home][kind] = compare(D[:, ::2], D[:, 1::2], True)
    return {
        "source": reference["source"],
        "echo_sha256": digest(ECHO),
        "dataset": "Tang et al. (2025) https://doi.org/10.6084/m9.figshare.28121846.v1, CC BY 4.0",
        "data_sha256": SHA,
        "raw_frames": sum(len(q) * len(q[0]) for q in radio.values()),
        "real": physical,
        "replay": model,
        "radio_calibration": {k: diagnostics(file, k, v) for k, v in radio.items()},
        "material_calibration": material(reference),
    }


if __name__ == "__main__":
    cmd = ArgumentParser()
    cmd.add_argument("archive", type=Path)
    print(json.dumps(report(cmd.parse_args().archive), indent=1, allow_nan=False))
