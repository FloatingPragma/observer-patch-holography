"""Locate two moving weak labels independently from opposite ends on Level 202."""

import json
from math import sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import fan, flight, network, support
from .registration import HERE, digest

# Indexed O,A,B,C,D, in the order of fan.HOLDERS. Each link begins
# on the side using 3,1,10. The port pairs appear in priority order.
START = (2, 4)
LAYERS = ((0,), (1, 3), (2,))
EVEN = [3, 1, 10]
ODD = [0, 2, 8]
C = 1 / sqrt(5)
HEIGHT = sqrt((1 - 2 * C) / 3)
PAIRS = support.PAIRS


def raw():
    source = fan.read()
    rec = json.loads((HERE / "ends.json").read_bytes())
    assert rec["source_sha256"] == digest(fan.FILE)
    assert rec["visits"] == [list(g) for g in LAYERS]
    assert rec["upper_lower"] == [list(t) for t in PAIRS]
    assert rec["terminal_write"] == 6 and rec["initial"] == list(START)
    for key in ("manifest_sha256", "release", "run"):
        assert rec[key] == source[key]
    return source, rec


def plant(other_colours=False):
    holders = fan.HOLDERS
    stock = [1, 2, 4, 3, 5] if other_colours else [1, 1, 4, 1, 5]
    plant = Sector(
        [(holders[i], holders[j]) for i, j in fan.EDGES],
        dict(zip(holders, stock, strict=True)),
        [-2, 0, 1, 3],
    )
    assert plant.layers == LAYERS and plant.exterior == (0,) * 5
    labels = np.array(plant.words)[:, [plant.owners.index(a) for a in holders]]
    sites = [(int(np.argmax(row == 4)), int(np.argmax(row == 5))) for row in labels]
    return plant, np.array([PAIRS.index(t) for t in sites])


def confirm_release(rec):
    machine, keys = plant()
    ix = np.argsort(keys)
    assert np.array_equal(keys[ix], np.arange(20))
    fields = np.array(machine.fluxes)[ix]
    for q, line in zip(fields, rec["at_six"], strict=True):
        assert line["both_ends"] == np.stack([q, -q], axis=1).tolist()
    rho = machine.launch()
    measured = abs(rho) ** 2
    layers = [expm(-1j * machine._generator(k)) for k in machine.layers]
    for t, (untouched, watched) in enumerate(
        zip(rec["at_stop"], rec["after_each_visit"], strict=True)
    ):
        np.testing.assert_allclose(
            abs(machine.evolve(t)[ix]) ** 2, untouched, atol=2e-13, rtol=0
        )
        np.testing.assert_allclose(measured[ix], watched, atol=2e-13, rtol=0)
        measured = abs(layers[t % 3]) ** 2 @ measured
    return fields


def integer_check(fields):
    # Split the simultaneous visit into two commuting factors. The first
    # pays all prices except CD, the second pays CD alone.
    err = support.budget()
    weights = fields**2
    full = weights.sum(axis=1)
    price = [full, full - weights[:, 3], full, weights[:, 3]]
    v = [(support.SCALE if t == START else 0, 0) for t in PAIRS]
    for k in [0, 1, 3, 2] * 2:
        a, b = fan.EDGES[k]
        move = list(range(5))
        move[a], move[b] = b, a
        perm = [PAIRS.index((move[i], move[j])) for i, j in PAIRS]
        v = support.advance(v, price[k].tolist(), perm)
    nums = support.numerators(v)
    den = support.SCALE**2
    assert support.F(min(nums), den) - err > support.F(419, 10**6)
    return {
        "numerators": [str(p) for p in nums],
        "denominator": str(den),
        "absolute_error": str(err),
    }


def calibration():
    # Independent signed pilots, in the existing frames. raw_R aligns
    # transported polarizations. Its extension to spatial ranges must
    # also reverse each inward bearing to the corresponding outward one.
    left, right, U, V, raw_R = network.calibration(
        network.read()["hand"], network.colour_bank()
    )
    local = np.linalg.solve(U, left).T
    away = np.linalg.solve(V, right).T
    n = np.cross(away[0], away[2])
    reflection = np.eye(3) - 2 * np.outer(n, n) / (n @ n)
    spatial = raw_R @ reflection
    a, b = local[EVEN], -away[ODD]
    np.testing.assert_allclose(a @ spatial, b, atol=2e-12, rtol=0)
    np.testing.assert_allclose(spatial @ spatial.T, np.eye(3), atol=2e-12)
    return a, b, raw_R, spatial


def charts(src):
    a, b, p, r = calibration()
    # Team A integrates holder reports with A as its local origin.
    # Team O retains the opposite records with the junction as origin.
    edges = np.array(src["contacts"])
    first = a[[EVEN.index(i) for i in edges[:, 2]]]
    second = b[[ODD.index(i) for i in edges[:, 3]]]

    def from_steps(D, origin):
        incidence = np.eye(5)[edges[:, 1]] - np.eye(5)[edges[:, 0]]
        return np.linalg.solve(
            np.vstack([incidence, np.eye(5)[origin]]), np.vstack([D, np.zeros(3)])
        )

    x, y = from_steps(first, 1), from_steps(second, 0)
    shift = y[1]
    np.testing.assert_allclose(x @ r + shift, y, atol=2e-12, rtol=0)
    return x, y, second, r, shift, from_steps((first @ p + second) / 2, 0)


def decode(row, links, origin):
    # At O's team the reported sign is the second one. Decode from
    # the sizes of the components left on the other side of each cut.
    f = -np.array(row["both_ends"])[:, 1]
    missing = np.array([2, 1, 1, 4]) - f
    assert np.isin(missing, [0, 1, 4, 5]).all()
    left = np.stack([missing % 4, missing // 4])
    assert np.isin(left, [0, 1]).all()
    # The junction is on the first side only on CD.
    return origin + (np.array([0, 0, 0, 1]) - left) @ links


def normals():
    # The three identical background colours remain in the symmetric
    # product of the same polarization, independent of both tag sites.
    p = flight.spectrum()
    j = p - p.conj()
    settings = []
    for sign, ports in [(1, EVEN), (-1, ODD)]:
        w, v = np.linalg.eigh(sign * j[ports].sum(axis=0))
        assert abs(w[-1] - 3 * HEIGHT) < 1e-12
        settings.append(np.outer(v[:, -1], v[:, -1].conj()))
    return p, settings


def range_reports(rec, src):
    # Twelve fixed preparations. Subtract the opposite preparation at
    # the same filter. No fitted positions or free rotations are used.
    p = flight.spectrum()
    axes = rec["filter_ports"]
    assert axes == EVEN + ODD
    opposite = np.array(
        [np.argmin(np.linalg.norm(p - m.conj(), axis=(1, 2))) for m in p]
    )
    np.testing.assert_allclose(p[opposite], p.conj(), atol=1e-12)
    posts = np.array(src["contacts"])
    l = [axes.index(port) for port in posts[:, 2]]
    r = [axes.index(port) for port in posts[:, 3]]
    scores = []
    for row, prob in zip(rec["at_six"], rec["at_stop"][6], strict=True):
        observed = np.array(row["joint_port_pass"])
        expect = prob * np.einsum("mij,pji->mp", p, p[axes]).real
        np.testing.assert_allclose(expect, observed, atol=2e-13, rtol=0)
        signed = (observed - observed[opposite]) / prob
        d = np.array([2, 1, 1, 4]) - np.array(row["both_ends"])[:, 0]
        cut = d % 4 - d // 4
        x, y = signed[:, l] @ cut, -signed[:, r] @ cut
        # Report both local squares and the older pre-averaged detector.
        scores.append(
            [float(x @ x / 4), float(y @ y / 4), float((x + y) @ (x + y) / 16)]
        )
    return scores


def measure_heights(rec, src):
    p, settings = normals()
    posts = np.array(src["contacts"])
    result = []
    for row, prob in zip(rec["at_six"], rec["at_stop"][6], strict=True):
        i, j = [fan.HOLDERS.index(site) for site in row["sites"]]
        assert row["detector"] in fan.HOLDERS and row["detector"] not in row["sites"]
        observed = np.array(row["joint_normal_pass"])
        for r, rho in zip(observed, settings, strict=True):
            y = flight.analyse(p, rho, np.ones(3) * np.sqrt(prob))
            np.testing.assert_allclose([y["plus"], y["minus"]], r, atol=2e-13, rtol=0)
        signed = (observed[:, 0] - observed[:, 1]) / prob
        f = np.array(row["both_ends"])[:, 0]
        d = np.array([2, 1, 1, 4]) - f
        cut = d % 4 - d // 4
        value = np.array([cut @ signed[0, posts[:, 2]], -cut @ signed[1, posts[:, 3]]])
        # A held-out fixed polarizer predicts which side the tags
        # occupy using only the sign and magnitude of this sum.
        expected = HEIGHT * ((src["at_0"][j] % 2) - (src["at_0"][i] % 2))
        np.testing.assert_allclose(value, expected, atol=3e-11, rtol=0)
        result.append(value.tolist())
    return result


def run():
    source, rec = raw()
    fields = confirm_release(rec)
    bounds = integer_check(fields)
    x, y, links, R, t, flat = charts(source)
    heights = measure_heights(rec, source)
    readings = range_reports(rec, source)
    reports = []
    errors = []
    for row, observed, scores in zip(rec["at_six"], heights, readings, strict=True):
        ids = [fan.HOLDERS.index(h) for h in row["sites"]]
        one = x[ids]
        two = decode(row, links, y[0])
        va = (one - x[list(START)]) / 6
        vo = (two - y[list(START)]) / 6
        disp = one[1] - one[0]
        alt = flat[ids[1]] - flat[ids[0]]
        np.testing.assert_allclose(
            scores, [disp @ disp, disp @ disp, alt @ alt], atol=1e-10, rtol=0
        )
        errors.append(
            [
                np.linalg.norm(one @ R + t - two),
                np.linalg.norm(va @ R - vo),
                np.linalg.norm(disp @ R - (two[1] - two[0])),
            ]
        )
        reports.append(
            {
                "upper_lower": ids,
                "mean_per_write_A": va.tolist(),
                "mean_per_write_O": vo.tolist(),
                "bearing_A": (disp / np.linalg.norm(disp)).tolist(),
                "signed_heights": observed,
                "A_O_averaged_squares": scores,
            }
        )
    assert np.max(errors) < 1e-11

    def squares(X):
        return np.sum((X[:, None] - X[None, :]) ** 2, axis=2)

    # Four different centres, the same distance between the partners.
    same_size = [(1, 2), (1, 3), (2, 3), (0, 4)]
    centre = x[np.array(same_size)].mean(axis=1)
    support_pairs = [(i, 4) for i in (0, 1, 3)] + [(2, j) for j in (0, 1, 3)]
    table = np.array([(x[[i, j]] - x[list(START)]).flatten() for i, j in support_pairs])
    addresses = np.array(PAIRS)
    lower_c = [
        float(np.array(rec[key][6])[addresses[:, 1] == 3].sum())
        for key in ("at_stop", "after_each_visit")
    ]
    return {
        "manifest_sha256": source["manifest_sha256"],
        "collider_sha256": digest(HERE / "ends.json"),
        "observer_A": x.tolist(),
        "observer_O": y.tolist(),
        "linear": R.tolist(),
        "shift": t.tolist(),
        "max_errors": np.max(errors, axis=0).tolist(),
        "squared_ranges": squares(y).tolist(),
        "averaged_squared_ranges": squares(flat).tolist(),
        "terminal": reports,
        "all_twenty": bounds,
        "six_displacements_abs_det": float(abs(np.linalg.det(table))),
        "same_size": [list(pair) for pair in same_size],
        "centres_abs_det": float(abs(np.linalg.det(centre[1:] - centre[0]))),
        "lower_at_C_unwatched_and_watched": lower_c,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
