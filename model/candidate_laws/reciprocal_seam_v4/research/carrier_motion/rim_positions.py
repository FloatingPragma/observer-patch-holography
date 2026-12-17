"""Fresh stopped transfer surveys. Use two different route trees.

A trip gives three summed signed readings and the two local reference
calibrations. The position reader has no list of contacts. The final
audit opens the independent material reconstruction.
"""

import json
from itertools import pairwise

import networkx as nx
import numpy as np
import scipy.sparse as sp
from scipy.spatial.distance import pdist

from ....reciprocal_seam.electric import swap_term
from . import lap_map, network, registration, turn_records, turn_survey

HERE = registration.HERE
SCALE = 10**7
DATA = HERE / "rim_readings.json"


def cold(c, corners, d, table):
    """Evaluate the summed signals by reciprocity of a cold launch."""
    centre = table["centre_write"]
    offsets = np.asarray(table["offsets"])
    if offsets.max() != centre or offsets.min() < 1:
        raise ValueError("Missing clock stops")
    weight = np.array(table["integer_weights"], dtype=float)
    if min(weight) <= 0:
        raise ValueError("Negative sampling weight")
    w = np.zeros(2 * centre + 1)
    for sign in (-1, 1):
        np.add.at(w, centre + sign * offsets, weight / (2 * weight.sum()))
    C = sp.csr_matrix(c)
    K = C @ sp.diags(2 / (3 * np.array(corners))) @ C.T
    now = d.copy()
    prev = d.copy()
    out = np.zeros_like(d)
    for z in w:
        out += z * now
        prev, now = now, 2 * now - prev - K @ now
    return out


def routes(links, start, reverse):
    g = nx.Graph(links)
    tree = nx.bfs_tree(g, start, sort_neighbors=lambda x: sorted(x, reverse=reverse))
    names = sorted(g)
    trails = nx.single_source_shortest_path(tree, start)
    u = np.zeros((len(names), len(links)), dtype=int)
    for a, label in enumerate(names):
        tour = trails[label]
        # The shot carries a single colour. Choose balancing spectators
        # off the path and retain them on the parked copy.
        assert len(g) - len(tour) >= 3
        for i, j in pairwise(tour):
            l, r = (1, 0) if i < j else (0, 1)
            op = swap_term(l, r, 0)
            assert (op.left, op.right, op.amplitude) == (r, l, 1)
            u[a, links.index(tuple(sorted((i, j))))] = op.flux
    return names, u


def sample(mounted=False):
    source = lap_map.samples()["surveys"][1]
    cal = json.loads((HERE / "rim_filter.json").read_bytes())
    assert cal["records_sha256"] == registration.digest(lap_map.DATA)
    row = network.read()["levels"][1]
    for k in ("manifest_sha256", "archive_sha256"):
        assert row[k] == source[k]
    ports = network.archive(row, mounted)
    ids, ends, b, c = network.incidence(row)
    links = [tuple(map(int, t)) for t in ids[ends]]
    # The trit kernel and two trained sets of three reference contacts.
    material = json.loads(turn_survey.DATA.read_bytes())
    sensors = cal["levels"][1]["receivers"]
    reports = []
    heads = []
    for i, home in enumerate((152, 153)):
        pair = {e: tuple(p) for e, p in zip(links, ports, strict=True)}
        ref = material["teams"][str(home)]["references"]
        keys = [pair[min(a, b), max(a, b)][int(a > b)] for a, b in ref]
        heads.append(keys)
        probs = turn_records.kernel(reverse=bool(i))
        bank = turn_survey.SCALE * (probs[:, :, 2] - probs[:, :, 0])
        d = network.reports(bank[keys], ports)
        correct = cold(c, row["corners"], d, sensors[i])
        names, u = routes(links, home, bool(i))
        div = (b.T @ u.T).T
        np.testing.assert_array_equal(
            div,
            np.eye(len(ids), dtype=int)[names.index(home)]
            - np.eye(len(ids), dtype=int),
        )
        sums = -u @ correct
        # No names, incidence, lengths or directions of intervening
        # contacts in this output. Retain the endpoint trial identifiers.
        reports.append(
            {
                "home": home,
                "clock_link": sensors[i]["link"],
                "horizon": 2 * sensors[i]["centre_write"],
                "allowed_links_per_preparation": int(abs(u).sum(axis=1).max()),
                "reference_gram": bank[np.ix_(keys, keys)].round(13).tolist(),
                "blind_totals": np.rint(sums * SCALE).astype(int).tolist(),
                "without_filter": np.rint((-u @ d) * SCALE).astype(int).tolist(),
            }
        )
    return {
        "scope": "2a. Simulated expectations. Three signed electric totals per launch, on uniform random contact reports with the two end signs and three trit references. Totals include multiplication by the number of links. No contact map in the position reader. Assigned common release and clock stops.",
        "source": material["source"],
        "training_sha256": registration.digest(HERE / "rim_filter.json"),
        "scale": SCALE,
        "contacts": len(links),
        "targets": names,
        "panels": reports,
        "reference_cross": bank[np.ix_(*heads)].round(13).tolist(),
    }


def recover(record):
    train = json.loads((HERE / "rim_filter.json").read_bytes())
    if record["training_sha256"] != registration.digest(HERE / "rim_filter.json"):
        raise ValueError("Inconsistent pilot")
    names = record["targets"]
    points = []
    axes = []
    check = []
    results = []
    for rep, control in zip(
        record["panels"], train["levels"][1]["receivers"], strict=True
    ):
        if (
            rep["clock_link"] != control["link"]
            or rep["horizon"] != 2 * control["centre_write"]
        ):
            raise ValueError("Clock not registered")
        basis = np.linalg.cholesky(rep["reference_gram"])
        axes.append(basis)
        x = np.linalg.solve(basis, np.array(rep["blind_totals"]).T / record["scale"]).T
        raw = np.linalg.solve(
            basis, np.array(rep["without_filter"]).T / record["scale"]
        ).T
        # ||D||_F <= sqrt(m), where D is in the orthonormal frame.
        # Cold cosines have gain <= sqrt(3/2). The l1 correction acts
        # before projection on the three reference axes.
        cal = control["certificate"]["exact_weight_l1_radius"]
        radius = (
            np.sqrt(1.5 * record["contacts"] * rep["allowed_links_per_preparation"])
            * cal
        )
        radius += (
            np.sqrt(3) * 5.01e-8 / np.linalg.svd(basis, compute_uv=False)[-1] + 1e-10
        )
        points.append(x)
        check.append(raw)
        sep = float(pdist(x).min())
        if sep <= 2 * radius:
            raise ValueError("Unresolved sites")
        results.append(
            {
                "home": rep["home"],
                "position_radius": float(radius),
                "minimum_range": sep,
                "range_lower": sep - 2 * float(radius),
                "guide": [x[names.index(t)].tolist() for t in registration.GUIDE],
            }
        )
    rotation = np.linalg.solve(axes[0], record["reference_cross"]) @ np.linalg.inv(
        axes[1].T
    )
    np.testing.assert_allclose(rotation @ rotation.T, np.eye(3), atol=1e-11)
    i = names.index(0)
    shift = points[1][i] - points[0][i] @ rotation
    mismatch = float(
        np.max(np.linalg.norm(points[0] @ rotation + shift - points[1], axis=1))
    )
    if mismatch > 2 * sum(s["position_radius"] for s in results):
        raise ValueError("Frames disagree")
    return (
        points,
        rotation,
        shift,
        {
            "panels": results,
            "orthogonal": rotation.tolist(),
            "translation": shift.tolist(),
            "maximum_frame_disagreement": mismatch,
            "ranges": len(pdist(points[0])),
            "maximum_range_difference": float(
                abs(pdist(points[0]) - pdist(points[1])).max()
            ),
            "uncorrected_max_range_difference": float(
                abs(pdist(check[0]) - pdist(check[1])).max()
            ),
        },
    )


def make():
    readings = json.loads(DATA.read_bytes())
    points, _, _, data = recover(readings)
    archive = json.loads(turn_survey.DATA.read_bytes())
    if archive["source"] != readings["source"]:
        raise ValueError("Different survey")
    graph = turn_survey.circuit(archive["arcs"])
    assert readings["targets"] == graph[1]
    for i, rec in enumerate(data["panels"]):
        other = turn_survey.decode(archive["teams"][str(rec["home"])], graph)[0]
        discrepancy = np.linalg.norm(points[i] - other, axis=1).max()
        assert discrepancy < rec["position_radius"]
        rec["independent_material_max_difference"] = float(discrepancy)
    return {
        "scope": "2b. Compare the two anonymous contact sums before opening the separate survey of local colour turns. Same trit calibration and booked unit. Optical time and proper lengths require further calibration.",
        "source": readings["source"],
        "readings_sha256": registration.digest(DATA),
        **data,
    }


if __name__ == "__main__":
    import sys

    print(
        json.dumps(
            sample("--mounted" in sys.argv) if "--records" in sys.argv else make(),
            indent=1,
            allow_nan=False,
        )
    )
