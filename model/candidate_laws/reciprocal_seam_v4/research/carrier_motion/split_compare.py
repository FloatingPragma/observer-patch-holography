"""Two local port surveys at the next junction, with an opposite-order test.

The inverse reads site names, directed reports and setting counts. A common
twelve-filter calibration and addition along uniquely identified paths are
the apparatus. Only registered contact pairs enter the comparison.
"""

import json
from math import exp, sqrt

import networkx as nx
import numpy as np

from . import boundary_ruler, ruler_source
from .registration import HERE, digest

FILE = HERE / "split_ports.json"
NAMES = "ABCDEFGHI"
LEVELS = np.array([-1, -1 / sqrt(5), 1 / sqrt(5), 1])
STEP = 0.005
STOP = 0.0015


def score(data, n):
    counts = np.asarray(data)
    assert np.all(counts >= 0) and np.all(counts.sum(axis=-1) == n)
    return (counts[..., 0] - counts[..., 1]) / n


def calibration(data, n):
    """The table entries have four possible values on this filter family."""
    edges = nx.Graph()
    raw = {}
    snapped = {}
    for (i, j), row in data.items():
        edges.add_edge(i, j)
        x = score(row, n)
        y = LEVELS[np.argmin(abs(x[:, None] - LEVELS), axis=1)]
        if np.max(abs(x - y)) > STEP:
            raise ValueError("Unresolved contact calibration")
        raw[i, j], raw[j, i] = x / 2, -x / 2
        snapped[i, j], snapped[j, i] = y / 2, -y / 2
    assert nx.is_tree(edges) and set(edges) == set(NAMES)

    def survey(table):
        p = {"C": np.zeros(12)}
        for i, j in nx.bfs_edges(edges, "C"):
            p[j] = p[i] + table[i, j]
        return np.array([p[i] for i in NAMES])

    return survey(raw), survey(snapped)


def axes(table, stops, anchors):
    ids = [NAMES.index(i) for i in anchors]
    zero = table[ids[0]]
    v = table[ids[1:]] - zero
    gram = v @ v.T
    transform = np.linalg.solve(np.linalg.cholesky(gram), v).T
    assert abs(transform.T @ transform - np.eye(3)).max() < 1e-12
    assert abs((table @ transform) @ transform.T - table).max() < 1e-12
    return (
        (table - zero) @ transform,
        (stops - zero) @ transform,
        float(np.linalg.det(gram)),
    )


def compare(d):
    return [
        float(np.linalg.norm(d[NAMES.index(i)] - d[NAMES.index(j)]))
        for i, j in ("AH", "AI", "FH", "FI")
    ]


def shared(ref, maps):
    """The B,D calibration is the same one used on the first seven sites."""
    counts = json.loads(boundary_ruler.COUNTS.read_bytes())
    assert digest(boundary_ruler.COUNTS) == ref["input_sha256"]
    bank, shots = counts["apertures"][NAMES], counts["attempts_per_sign"]
    row = ref["surveys"][NAMES]
    assert bank["receivers"] == row["ends"] == "AFEHI"
    b = [-1, 0, 1, 1, -1]
    j = row["passed"].index(b)
    co = np.array(row["profiles"])[:, j]
    end = boundary_ruler.reader(bank["from_A_0_to_20"], shots)
    zero = boundary_ruler.reader(bank["yes"], shots)[:, 2]
    signal = (end - zero) @ b
    diff = []
    for x, v in maps:
        axis = x[3] - x[1]
        axis *= 2 / (axis @ axis)
        assert np.max(abs((x - x[2]) @ axis - co)) < 1e-12
        diff.append((v - x[2]) @ axis - signal)
    return {
        "profile": co.tolist(),
        "terminal_weights": b,
        "means_from_ends": signal.tolist(),
        "max_mean_difference": float(np.max(np.abs(diff))),
        "max_velocity_difference_per_write": float(
            np.max(np.abs(np.diff(diff, axis=1))) / 5
        ),
    }


def run():
    original = ruler_source.read()
    data = json.loads(FILE.read_bytes())
    for k in ("release", "run", "seed", "manifest_sha256"):
        assert original[k] == data[k]
    assert data["registration_sha256"] == digest(ruler_source.FILE)
    assert list(data["sites"].values()) == original["names"]
    n, m = data["attempts_per_filter"], data["motion_attempts_per_filter"]
    assert n == 2**22 and m == 2**26
    readings = {}
    maps = []
    for team, anchors in (("ACEFG", "CBDG"), ("BDHI", "GDBC")):
        reports = data["reports"][team]
        assert {"".join(sorted(k)) for k in reports} == set(
            ruler_source.check(original)
        )
        assert all(i in team and j not in team for i, j in reports)
        raw, x = calibration(reports, n)
        times = 1.5 * score(data["motion"][team], m)
        loc, z, det = axes(x, times, anchors)
        chord = np.array(
            [x[NAMES.index(i)] - x[NAMES.index(j)] for i, j in ("DB", "AF", "EG", "HI")]
        )
        d, h, k, g = chord
        assert np.linalg.norm(g - d) < 1e-12 and np.linalg.norm(h - k + d) < 1e-12
        assert np.linalg.matrix_rank(chord, tol=1e-12) == 2
        known = compare(x)
        observed = compare(raw)
        e = 5 * sqrt(3) * STEP
        assert observed[0] - observed[1] > 2 * e and observed[2] - observed[3] > 2 * e
        series = z[:-1]
        singular = np.linalg.svd(series - series.mean(axis=0), compute_uv=False)
        bound = 3 * sqrt(3) * STOP
        assert len(series) == 21 and singular[2] > sqrt(21) * bound
        gap = np.linalg.norm(times[-1])
        assert abs(gap - np.linalg.norm((x[1] + x[3]) / 2)) < bound
        readings[team] = {
            "anchors": anchors,
            "anchor_gram_det": det,
            "positions": loc.tolist(),
            "ranges": known,
            "raw_ranges": observed,
            "means": series.tolist(),
            "per_write": (np.diff(series, axis=0) / 5).tolist(),
            "singular_values": singular.tolist(),
            "mixture_offset_from_C": float(gap),
        }
        maps.append((loc, series))
    (x, v), (y, w) = maps
    ids = [2, 1, 3, 6]
    a, b = x[ids], y[ids]
    rot = np.linalg.solve(a[1:] - a[0], b[1:] - b[0])
    shift = b[0] - a[0] @ rot
    assert abs(rot.T @ rot - np.eye(3)).max() < 1e-12
    assert abs(x @ rot + shift - y).max() < 1e-12
    delta = v @ rot + shift - w
    pos = float(np.linalg.norm(delta, axis=1).max())
    vel = float(np.linalg.norm(np.diff(delta, axis=0) / 5, axis=1).max())
    assert pos < 2 * bound and vel < 4 * bound / 5
    ref = json.loads((HERE / "boundary_ruler.json").read_bytes())
    assert ref["manifest_sha256"] == data["manifest_sha256"]
    f = np.array(ref["surveys"][NAMES]["profiles"])
    assert np.array_equal(f[1] + f[3], 2 * f[2])
    assert np.linalg.matrix_rank(np.column_stack((x - x[2], f - f[2])), tol=1e-10) == 6
    risk = 2 * 192 * exp(-n * (STEP - 1e-10) ** 2 / 2) + 2 * 528 * exp(
        -m * (STOP - 1e-10) ** 2 / 2
    )
    return {
        "manifest_sha256": original["manifest_sha256"],
        "input_sha256": digest(FILE),
        "field_sha256": digest(HERE / "boundary_ruler.json"),
        "range_order": ["AH", "AI", "FH", "FI"],
        "teams": readings,
        "shared": shared(ref, maps),
        "rotation": rot.tolist(),
        "translation": shift.tolist(),
        "largest_position_difference": pos,
        "largest_velocity_difference_per_write": vel,
        "range_error_bound": e,
        "position_error_bound": bound,
        "matrix_error_bound": sqrt(21) * bound,
        "sampling_risk": risk,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
