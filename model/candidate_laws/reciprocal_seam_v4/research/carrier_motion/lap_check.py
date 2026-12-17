"""Independent controls on the two screens and a spatial readout.

Open the circuit enrolments only after the two operator reconstructions.
Compare their predictions with the first-order electric and curl updates.
At Level 2 place a circuit by averaging the surveyed positions of its
steps. This choice of location is part of the tested interpretation.
"""

import itertools
import json
from fractions import Fraction as F
from math import sqrt

import networkx as nx
import numpy as np

from . import lap_map, lap_tapes, registration, tap_address, turn_survey

SCALE = 10**7
HOLD = (1, 4, 16, 137)
PAIR = (49, 48)
HERE = registration.HERE


def opened(data, row, c):
    """Read the two proposed charts against the independent enrolment key."""
    n = len(row["corners"])
    counts = np.array(row["corners"])
    reference = None
    for i, panel in enumerate(data["panels"]):
        labels = np.array(panel["canonical_names"])
        perm, sign = lap_tapes.program(data["level"], i, n)
        assert set(np.array(panel["lap_signs"]) * sign) == {sign[0]}
        to_native = perm[np.argsort(labels)]
        if reference is not None:
            np.testing.assert_array_equal(to_native, reference)
        reference = to_native
        solve = panel["unknown_step_given_total"]
        np.testing.assert_array_equal(
            solve["corners_by_canonical_name"], counts[to_native]
        )
        a, b = map(F, solve["scale_rational_bounds"])
        assert a <= F(2, 3) <= b
    p = np.zeros((n, n))
    lap = c.T @ c
    for i, entries in enumerate(data["canonical_operator"]):
        for j, a, b in entries:
            f, g = reference[[i, j]]
            assert a * 3 * counts[f] == 2 * b * lap[f, g]
            p[f, g] = a / b
    np.testing.assert_array_equal(p != 0, lap != 0)
    return p


def fresh(c, counts, p, sensors):
    """Use only the initial electric effects and the decoded operator for forecasts."""
    z = c.astype(float)
    prev = z.copy()
    e = z.copy()
    r = np.zeros_like(p)
    measured = []
    validation = np.ones(len(e), dtype=bool)
    validation[sensors] = False
    for t in range(1, 1 + max(HOLD)):
        z, prev = 2 * z - prev - z @ p, z
        r -= c.T @ e
        e += c @ (2 * r / (3 * counts[:, None]))
        if t == 1:
            first = np.rint(e * SCALE) / SCALE
        if t in HOLD:
            rounded = np.rint(e[validation] * SCALE) / SCALE
            delta = abs(z[validation] - rounded)
            assert delta.max() <= 5.01e-8
            measured.append(
                {
                    "write": t,
                    "held_link_means": int(delta.size),
                    "resolved_nonzero": int(np.count_nonzero(rounded)),
                    "max_difference": float(delta.max()),
                }
            )
    return measured, first


def path_to(f, c, sensors, p):
    """A remote zero and a path avoiding the training links."""
    graph = nx.Graph()
    for i, row in enumerate(c):
        if i not in sensors and row.any():
            a, b = map(int, np.flatnonzero(row))
            graph.add_edge(a, b, idx=i)
    active = np.flatnonzero(p[f] < 0)
    for h in sorted(graph):
        if h != f and not p[h, active].any() and nx.has_path(graph, h, f):
            path = nx.shortest_path(graph, h, f)
            return path, [(graph[a][b]["idx"], b) for a, b in itertools.pairwise(path)]
    raise ValueError("No remote zero accessible")


def readout(f, edges, c, z, p, first, sensors, dirs):
    path, terms = path_to(f, c, sensors, p)
    # The sum integrates the oriented potential differences to f.
    series = sum(c[i, b] * first[i] for i, b in terms)
    coeff = ((z - z[f]) @ dirs.T) ** 2 / 2
    coeff[p[f] >= 0] = 0
    predicted = -p[f] @ coeff
    values = series @ coeff
    radius = len(terms) * coeff.sum(axis=0) / (2 * SCALE) + 1e-11
    assert np.all(abs(values - predicted) < radius)
    # The first six readings are coordinate squares and pair sums.
    # Reconstruct the symmetric second moment from the measurements.
    mat = np.diag(values[:3])
    err = np.diag(radius[:3])
    for t, (i, j) in enumerate(((0, 1), (0, 2), (1, 2)), start=3):
        mat[i, j] = mat[j, i] = (values[t] - values[i] - values[j]) / 2
        err[i, j] = err[j, i] = (radius[t] + radius[i] + radius[j]) / 2
    lower = np.linalg.eigvalsh(mat)[0] - abs(err).sum(axis=1).max()
    assert lower > 0
    return {
        "lap": f,
        "path_from_remote_zero": path,
        "held_link_signs": [[*edges[i], int(c[i, b])] for i, b in terms],
        "predicted": predicted.tolist(),
        "measured": values.tolist(),
        "radii": radius.tolist(),
        "minimum_eigenvalue_lower": float(lower),
    }


def placement(row, links, c, p, first, sensors):
    survey = json.loads(turn_survey.DATA.read_bytes())
    for key in ("manifest_sha256", "archive_sha256"):
        assert row[key] == survey["source"][key]
    graph = turn_survey.circuit(survey["arcs"])
    teams = [turn_survey.decode(survey["teams"][key], graph) for key in ("152", "153")]
    rot, shift, _ = turn_survey.match(graph, *teams)
    ends = np.array([[graph[1].index(k) for k in pair] for pair in links])

    def centres(x):
        return abs(c.T) @ x[ends].mean(axis=1) / abs(c.T).sum(axis=1)[:, None]

    z = centres(teams[0][0])
    other = centres(teams[1][0])
    e = abs(z @ rot + shift - other).max()
    assert e < 1e-10
    axes = np.eye(3)
    dirs = np.vstack(
        (axes, axes[0] + axes[1], axes[0] + axes[2], axes[1] + axes[2], teams[0][2][:2])
    )
    assert p[PAIR] < 0
    two = [readout(f, links, c, z, p, first, sensors, dirs) for f in PAIR]
    for f, rec in zip(PAIR, two, strict=True):
        alt = -p[f] @ (((other - other[f]) @ (dirs @ rot).T) ** 2 / 2)
        np.testing.assert_allclose(alt, rec["predicted"], atol=1e-11, rtol=0)
    y = np.array([a["measured"][-2:] for a in two])
    r = np.array([a["radii"][-2:] for a in two])
    assert np.all(y > r)
    ratio = (y - r).diagonal().prod() / ((y + r)[0, 1] * (y + r)[1, 0])
    return {
        "registration_sha256": registration.digest(turn_survey.DATA),
        "links_for_last_two_directions": teams[0][3]["references"][:2],
        "frame_error": float(e),
        "selected_pair": two,
        "cross_ratio_lower": float(ratio),
        "relative_error_floor_one_form": (sqrt(ratio) - 1) / (sqrt(ratio) + 1),
    }


def make():
    data = json.loads((HERE / "lap_map.json").read_bytes())
    assert data["input_sha256"] == registration.digest(lap_map.DATA)
    levels = []
    for survey in data["levels"]:
        level = survey["level"]
        row, links, _, c, _ = tap_address.component(level)
        for key in ("manifest_sha256", "archive_sha256"):
            assert row[key] == survey[key]
        p = opened(survey, row, c)
        sensors = [links.index(pair) for pair in tap_address.TAPS[level]]
        report, first = fresh(c, np.array(row["corners"]), p, sensors)
        case = {
            "level": level,
            "manifest_sha256": row["manifest_sha256"],
            "archive_sha256": row["archive_sha256"],
            "held": report,
        }
        if level == 2:
            case["material_placement"] = placement(row, links, c, p, first, sensors)
        levels.append(case)
    return {
        "scope": "New simulated follow-ups. A zero-delay circuit survey supplies the contact readout after reconstruction. Positions are the surveyed means along each launch. Pair selected for directional variation from the fitted response before comparison with the fresh first-order means.",
        "operator_sha256": registration.digest(HERE / "lap_map.json"),
        "release": data["release"],
        "seed": data["seed"],
        "levels": levels,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
