"""Reconstruct chart positions from hand/field reports and from colour relays."""

import gzip
import json
from itertools import pairwise
from math import sqrt

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import spsolve

from ....reciprocal_seam.electric import swap_term
from . import flight, registration
from .registration import HERE

FIELD_PILOTS = [0, 1, 4]
RELAY_PILOTS = [5, 8, 9]
RECEIVERS = {1: 1, 2: 152, 3: 726, 4: 483}


def read():
    return json.loads(gzip.decompress((HERE / "stationary.json.gz").read_bytes()))


def colour_bank():
    # Common calibration for a colour arriving via a booked full swap.
    # Each port has its own unconditioned pass and opposite filter pass.
    p = flight.spectrum()
    for c in (1, 2, 3):
        move = swap_term(c, 0, 0)
        assert (move.left, move.right, move.flux, move.amplitude) == (0, c, -1, 1)
    return [flight.analyse(p, p[m], np.ones(3)) for m in range(12)]


def calibration(hand, colour):
    plus, minus = np.array(hand)
    h = sqrt(12) * (plus - minus)
    g = np.array([np.subtract(r["plus"], r["minus"]) for r in colour])
    a, b = FIELD_PILOTS, RELAY_PILOTS
    u = np.linalg.cholesky(h[np.ix_(a, a)])
    v = np.linalg.cholesky(g[np.ix_(b, b)])
    # A separate nine-entry local calibration at the shared origin.
    # The fitted positions and the list of contacts are unavailable here.
    cross = h[np.ix_(a, b)]
    r = np.linalg.solve(u, cross) @ np.linalg.inv(v.T)
    return h[a], g[b], u, v, r


def archive(row, mounted=False):
    info, graph, links, words = registration.source(row["level"], mounted)
    for k in ("archive_sha256", "manifest_sha256"):
        assert row[k] == info[k]
    homes = np.where(words[0] == 65535, -1, words[0].astype(int) >> 4)
    np.testing.assert_array_equal(homes, row["home_at_0"])
    assert set(graph) == set(np.flatnonzero(homes >= 0))
    seen = set()
    pairs = []
    for a, i, b, j, *_ in row["responses"]:
        assert a < b and (a, b) not in seen and a in graph and graph.has_edge(a, b)
        assert words[a, b] >> 4 == words[b, a] >> 4 == 1
        assert words[a, b] & 3 == i and words[b, a] & 3 == j
        seen.add((a, b))
        pairs.append([links[a, b][0], links[b, a][0]])
    assert len(seen) == graph.number_of_edges()
    return np.array(pairs)


def incidence(row):
    # E follows small to large. A row of B is target minus source.
    # Signed nonzero ids are -corner_count * change_of_face / 2.
    names = np.flatnonzero(np.array(row["home_at_0"]) >= 0)
    rows = row["responses"]
    ends = np.searchsorted(names, np.array([[r[0], r[2]] for r in rows]))
    m = len(rows)
    edge = np.arange(m)
    b = sp.csr_matrix(
        (np.tile([-1, 1], m), (np.repeat(edge, 2), ends.ravel())), shape=(m, len(names))
    )
    impulses = [(k, f) for k, r in enumerate(rows) for f in r[4:]]
    key, signed = np.array(impulses).T
    c = sp.csr_matrix(
        (np.sign(signed), (key, abs(signed) - 1)), shape=(m, len(row["corners"]))
    )
    if not (
        (b.T @ c).nnz == 0
        and c.shape[1] - 1 == m - len(names) + 1
        and (c.sum(axis=1) == 0).all()
        and abs(c).sum(axis=1).max() <= 2
        and connected_components(b.T @ b, directed=False, return_labels=False) == 1
        and connected_components(c.T @ c, directed=False, return_labels=False) == 1
    ):
        raise ValueError("Field replies do not span exactly the closed currents")
    return names, ends, b, c


def reports(bank, pairs):
    p, q = pairs.T
    return (bank[:, p] - bank[:, q]).T / 2


def field_survey(names, ends, c, raw):
    # Orthogonal projection off the measured changes. Fix one redundant
    # face potential. Integrate once from observer 0, checking every return.
    t = c[:, 1:].astype(float)
    stable = raw - t @ spsolve((t.T @ t).tocsc(), t.T @ raw)
    stars = [[] for _ in names]
    for k, (i, j) in enumerate(ends):
        stars[i].append((j, stable[k]))
        stars[j].append((i, -stable[k]))
    placed = np.zeros(len(names), bool)
    queue = [0]
    placed[0] = True
    x = np.zeros((len(names), 3))
    for i in queue:
        for j, step in stars[i]:
            if not placed[j]:
                x[j] = x[i] + step
                queue.append(j)
                placed[j] = True
    assert placed.all()
    np.testing.assert_allclose(
        x[ends[:, 1]] - x[ends[:, 0]], stable, atol=1e-10, rtol=0
    )
    return x, stable


def relay_survey(n, ends, raw, anchor):
    # Equal shares for the reported neighbours, with no face reports.
    # x_i = mean_j(x_j - d_ij). Ground the system at the second observer.
    i, j = ends.T
    w = sp.csr_matrix((np.ones(len(i)), (i, j)), shape=(n, n))
    w = w + w.T
    degree = np.asarray(w.sum(axis=0)).ravel()
    gain = np.zeros((n, 3))
    np.add.at(gain, i, -raw)
    np.add.at(gain, j, raw)
    use = np.arange(n) != anchor
    x = np.zeros_like(gain)
    l = (sp.diags(degree) - w).tocsr()[use][:, use]
    x[use] = spsolve(l.tocsc(), gain[use])
    np.testing.assert_allclose(degree[:, None] * x - w @ x, gain, atol=2e-10, rtol=0)
    return x


def solve(row, cal, pairs):
    hand, colour, u, v, r = cal
    names, ends, b, c = incidence(row)
    ref = int(np.flatnonzero(names == RECEIVERS[row["level"]])[0])
    a = reports(hand, pairs)
    z = reports(colour, pairs)
    f, stable = field_survey(names, ends, c, a)
    y = relay_survey(len(names), ends, z, ref)
    x = np.linalg.solve(u, f.T).T
    second = np.linalg.solve(v, y.T).T
    shift = second[0]
    np.testing.assert_allclose(x @ r + shift, second, atol=2e-10, rtol=0)
    return names, b, c, a, z, stable, x, y, second


def check_routes(row, names, b, x, raw, stable, u, second, r):
    # The field reader has no access to the path or the sighting below.
    # Compare only after computing its prediction.
    errors = []
    speed_errors = []
    arms = []
    fields = []
    for arm in row["transfer"]["arms"]:
        path = arm["path"]
        place = np.searchsorted(names, path)
        delta = x[place[-1]] - x[place[0]]
        times = []
        motion = []
        observations = []
        raw_signal = []
        for rec in arm["readings"]:
            field = np.array(rec["electric"])
            motion.append(np.linalg.solve(u, -field @ stable))
            raw_signal.append(np.linalg.solve(u, -field @ raw))
            times.append(rec["local_write"])
            tag = int(np.searchsorted(names, rec["presence"]))
            assert tag == place[min(times[-1], len(path) - 1)]
            observations.append(second[tag] - second[place[0]])
            source = np.zeros(len(names))
            source[tag] += 1
            source[place[0]] -= 1
            np.testing.assert_allclose(-b.T @ field, source, atol=1e-11, rtol=0)
        diff = np.array(motion) @ r - np.array(observations)
        errors.extend(np.linalg.norm(diff, axis=1))
        speed_errors.extend(
            np.linalg.norm(np.diff(diff, axis=0) / np.diff(times)[:, None], axis=1)
        )
        route = np.zeros(len(raw))
        for i, j in pairwise(place):
            edge = (b[:, j] - b[:, i]).toarray().ravel()
            (k,) = np.flatnonzero(abs(edge) == 2)
            route[k] -= int(edge[k]) // 2
        fields.append(route)
        arms.append(
            {
                "path": path,
                "writes": times,
                "velocity_between_readings": (
                    np.diff(motion, axis=0) / np.diff(times)[:, None]
                )
                .round(11)
                .tolist(),
                "raw_drift_after_arrival": float(
                    np.linalg.norm(raw_signal[-1] - raw_signal[len(path) - 1])
                ),
            }
        )
    return {
        "arms": arms,
        "range": float(np.linalg.norm(delta)),
        "raw_disagreement": float(
            np.linalg.norm(np.linalg.solve(u, (fields[0] - fields[1]) @ raw))
        ),
        "max_electric_position_error": float(max(errors)),
        "max_velocity_error": float(max(speed_errors)),
    }


def indistinguishable(row, names, c, x):
    # The input impulse is a sharp charge move. The two other links
    # measure its free electric response relative to no move.
    links = row["twins"]["links"]
    assert len(set(np.ravel(links))) == 6
    index = {(r[0], r[2]): k for k, r in enumerate(row["responses"])}
    src, i, j = [index[tuple(pair)] for pair in links]
    assert (c[i] - c[j]).nnz == 0 and c[i].nnz == 2
    panel = np.array(row["twins"]["receiver_by_launch"])
    np.testing.assert_array_equal(panel[0], np.eye(3))
    np.testing.assert_allclose(panel[:, 0, 1], panel[:, 0, 2], atol=1e-12, rtol=0)
    np.testing.assert_allclose(panel, panel.transpose(0, 2, 1), atol=1e-12, rtol=0)
    weights = 2 / (3 * np.array(row["corners"]))
    first = -float(c[src].multiply(c[i]).toarray()[0] @ weights)
    assert abs(first) > 0.001 and abs(panel[1, 1, 0] - first) < 1e-12
    a, u, v = x[np.searchsorted(names, links)]

    def bounds(y):
        d = np.linalg.norm(a[:, None, :] - y[None, :, :], axis=2)
        return [float(d.min()), float(d.max())]

    lo, hi = sorted([bounds(u), bounds(v)])
    assert hi[0] - lo[1] > 0.05
    return {
        "links": links,
        "endpoint_ranges": [bounds(u), bounds(v)],
        "first_response": first,
        "gap": hi[0] - lo[1],
    }


def stats(row, cal, pairs):
    from .separation import certify, witness

    u, _, r = cal[2:]
    names, b, c, raw, _, stable, x, y, second = solve(row, cal, pairs)
    ground = witness(y - y[0])
    certificate = certify(row, b, ground, cal[1], pairs)
    bridge = np.asarray(abs(c).sum(axis=1)).ravel() == 0
    np.testing.assert_array_equal(stable[bridge], raw[bridge])
    singular = np.linalg.svd(x - x.mean(axis=0), compute_uv=False) / sqrt(len(x))
    basis_map = np.linalg.solve(x[1:4], second[1:4] - second[0])
    shift = second[0]
    summary = {
        "level": row["level"],
        "field_observer": 0,
        "relay_observer": RECEIVERS[row["level"]],
        "holders": len(names),
        "links": b.shape[0],
        "fixed_rank": len(names) - 1,
        "cycles": c.shape[1] - 1,
        "bridges": int(bridge.sum()),
        "raw_faces_with_circulation": int(
            (np.linalg.norm(c.T @ raw, axis=1) > 1e-8).sum()
        ),
        "largest_corrected_circulation": float(abs(c.T @ stable).max()),
        "frame_difference_from_four_sites": float(np.linalg.norm(basis_map - r)),
        "shift": shift.tolist(),
        "frame_error": float(np.linalg.norm(x @ r + shift - second, axis=1).max()),
        "rms_widths": singular.tolist(),
        "thin_to_long": float(singular[2] / singular[0]),
        "certificate": certificate,
        "test": check_routes(row, names, b, x, raw, stable, u, second, r),
        "equal_waveforms": indistinguishable(row, names, c, x),
    }
    return summary, names, x, second, ground


def run(mounted=False, export=None):
    import csv

    data = read()
    colour = colour_bank()
    cal = calibration(data["hand"], colour)
    summary = []
    positions = []
    for row in data["levels"]:
        values, names, x, second, grid = stats(row, cal, archive(row, mounted))
        summary.append(values)
        for holder, a, b, w in zip(names, x, second, grid, strict=True):
            positions.append(
                [row["level"], int(holder), *a.round(11), *b.round(11), *w]
            )
    if export is not None:
        with export.open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(
                [
                    "level",
                    "holder",
                    "field_x",
                    "field_y",
                    "field_z",
                    "relay_x",
                    "relay_y",
                    "relay_z",
                    "pilot_5_scaled",
                    "pilot_8_scaled",
                    "pilot_9_scaled",
                ]
            )
            writer.writerows(positions)
    return {
        "source": "stationary.json.gz",
        "colour": colour,
        "field_axes": FIELD_PILOTS,
        "relay_axes": RELAY_PILOTS,
        "rotation": cal[-1].tolist(),
        "levels": summary,
    }


if __name__ == "__main__":
    import argparse
    from pathlib import Path

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mounted", action="store_true")
    p.add_argument("--positions", type=Path)
    args = p.parse_args()
    print(json.dumps(run(args.mounted, args.positions), indent=1, allow_nan=False))
