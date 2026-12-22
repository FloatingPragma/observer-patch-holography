"""Read the same 929 first-write archive with two fixed regional kernels."""

import json
from collections import defaultdict

import numpy as np

from ....chime import ports
from ....unison_loom import reader
from ....unison_reply.front import _contacts
from ....unison_spindle import law as spindle
from ....unison_weave.law import PLUS
from ..refinement import chart, read
from . import radial, reservoir


RADII = (0.4, 0.58)
SHIFTS = ((9, 5), (5, 21), (5, 33))


def weights(angle, radius, beta):
    """Use the supplied comparison geometry, in wall light-period units."""
    curvature = radial.patch(beta)["H"]
    if curvature:
        scale = (curvature * radial.R) ** 2
        cos_limit = 1 - scale * (1 - np.cos(radius))
        cos_distance = 1 - scale * (1 - np.cos(angle))
        return np.maximum(
            0,
            (cos_distance - cos_limit)
            / (curvature * np.sqrt(1 - cos_limit**2)),
        )
    distance = 2 * radial.R * np.sin(angle / 2)
    limit = 2 * radial.R * np.sin(radius / 2)
    return np.maximum(0, (limit**2 - distance**2) / (2 * limit))


def record_scores(info, tape, signs):
    """Predict the declared field and clock readings from the first reports."""
    mesh = reader.layout(info)
    words = read.words(info)[0].astype(int)
    left, right = mesh.pair.T
    code = words[left, mesh.slot[:, 0]]
    np.testing.assert_array_equal(tape["lab"][0, left, mesh.slot[:, 0]], right)
    gain = code // 3 % 3 - code // 27
    deviation_flux = (code // 27 + code // 9 % 3 - 2) * gain
    lo, hi = tape["lo"][0], tape["hi"][0]
    x, d = (lo + hi) / 2, (lo - hi) / 2
    r2 = x * x + d * d
    incoming_angle = d * np.sqrt((1 + 1 / r2) / 3)
    outgoing_angle = d * np.sqrt((1 + (1 - gain**2) / r2) / 3)
    links = reader.pulses(ports.H[mesh.port], incoming_angle)
    turns = reader.pulses(ports.H[mesh.port], outgoing_angle)
    traces, gradient = reader.loops_and_gradient(mesh, links)
    electric = gain[:, None, None] * reader.Y - gradient / 3
    new_traces, new_gradient = reader.loops_and_gradient(
        mesh, links @ reader.drift(electric)
    )
    kinetic = np.sum(abs(electric) ** 2, axis=(1, 2)) / 10
    corrected_kinetic = kinetic + np.trace(
        electric @ new_gradient, axis1=1, axis2=2
    ).real / 30
    faces = np.asarray(info["faces"])
    degree = np.bincount(faces.ravel())
    potential_change = -(
        new_traces[:, 0] + new_traces[:, 2] - traces[:, 0] - traces[:, 2]
    ) / 5 / (degree / 6)

    # Follow the two block amplitudes along the recorded reciprocal visits.
    # The strict controlled sign changes off-block interference but leaves
    # the reduced block-diagonal score distributions before read unchanged.
    opening = spindle.STEP @ PLUS
    paths = np.tile(opening, (mesh.n, 1))
    index = {tuple(pair): e for e, pair in enumerate(mesh.pair)}
    for a, b in _contacts(tape["lab"][0]):
        e = index[a, b]
        u = turns[e] @ paths[a]
        v = turns[e].conj().T @ paths[b]
        if gain[e]:
            paths[a], paths[b] = links[e].conj().T @ v, links[e] @ u
        else:
            paths[a], paths[b] = u, v
    pre = np.einsum("bi,ij,bj->b", paths.conj(), spindle.G, paths).real
    init = np.vdot(opening, spindle.G @ opening).real
    reset = np.vdot(PLUS, spindle.G @ PLUS).real
    post = np.where(signs[0] != 0, reset, pre)
    live = (words[:, -1] // 3 % 3 - 1) ** 2
    strict = np.isin(words, [22, 58]).sum(axis=1)
    initial_live = (words[:, 0] // 27 - 1) ** 2
    net = np.zeros(mesh.n, int)
    np.add.at(net, left, deviation_flux)
    np.add.at(net, right, -deviation_flux)
    np.testing.assert_array_equal(live + strict - initial_live, net)
    edges, corner_directions = chart.bearings(info)
    home_directions = chart.unit(corner_directions[faces].sum(axis=1))
    edge_directions = chart.unit(corner_directions[edges].sum(axis=1))
    axis = home_directions[8]

    def angles(directions):
        return np.arccos(np.clip(directions @ axis, -1, 1))

    return dict(
        home_angle=angles(home_directions),
        edge_angle=angles(edge_directions),
        corner_angle=angles(corner_directions),
        faces=faces,
        degree=degree,
        left=left,
        right=right,
        home={
            "ledger": live + strict,
            "clock_before_read": pre - init,
            "clock_after_reset": post - init,
            "reset_delta": post - pre,
        },
        edge={
            "radial_debit": gain**2 / 12,
            "kinetic": kinetic,
            "corrected_kinetic": corrected_kinetic,
        },
        corner=potential_change,
        deviation_flux=deviation_flux,
    )


def regional(scores, radius, beta, placement):
    """Shared seam counted once; distribute its energy or locate its midpoint."""
    w = weights(scores["home_angle"], radius, beta)
    left, right = scores["left"], scores["right"]
    if placement == "distributed":
        e = (w[left] + w[right]) / 2
        v = np.bincount(
            scores["faces"].ravel(),
            weights=np.repeat(w, 3),
            minlength=len(scores["degree"]),
        ) / scores["degree"]
    else:
        e = weights(scores["edge_angle"], radius, beta)
        v = weights(scores["corner_angle"], radius, beta)
    out = {key: float(w @ value) for key, value in scores["home"].items()}
    out.update({key: float(e @ value) for key, value in scores["edge"].items()})
    out["potential_change"] = float(v @ scores["corner"])
    out["field"] = out["kinetic"] + out["potential_change"]
    out["corrected_field"] = out["corrected_kinetic"] + out["potential_change"]
    out["weighted_flux"] = float((w[left] - w[right]) @ scores["deviation_flux"])
    return out


def report():
    geometries = {"flat": 1.0, "patch": radial.BETA}
    panels = defaultdict(lambda: defaultdict(list))
    for arm, (info, tape, signs) in reservoir.load():
        scores = record_scores(info, tape, signs)
        for geometry, beta in geometries.items():
            for placement in ("distributed", "midpoint"):
                pair = [regional(scores, radius, beta, placement) for radius in RADII]
                panels[f"{geometry}_{placement}"][arm[0]].append(pair)

    results = {}
    for label, panel in panels.items():
        means = {
            position: [
                {key: float(np.mean([row[i][key] for row in rows])) for key in rows[0][i]}
                for i in range(2)
            ]
            for position, rows in panel.items()
        }
        shifts = {}
        for a, b in SHIFTS:
            diff = [
                {key: means[b][i][key] - means[a][i][key] for key in means[a][i]}
                for i in range(2)
            ]
            shifts[f"{a}_to_{b}"] = {
                key: [diff[0][key], diff[1][key], diff[1][key] - diff[0][key]]
                for key in diff[0]
            }
        results[label] = shifts
    return results


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
