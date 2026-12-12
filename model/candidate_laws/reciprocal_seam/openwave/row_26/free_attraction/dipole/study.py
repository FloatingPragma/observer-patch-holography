"""Predict and check actual short-pulse motion beside Gauss-balanced electrodes."""

import argparse
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import expm_multiply

from ....experiments.star_source import chart
from ....receipts import matches
from .measure import analyze, detect, instrument, settings
from .release import EDGES, swaps, projective_line, flux

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[3] / "runs"


def labeled_check(medium):
    """Directly lift all 840 basis words to the six colour permutations."""
    tags, f, h2, lines = swaps(medium)
    perm = list(permutations((1, 2, 3)))
    signs = np.array(
        [
            (-1) ** sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3))
            for p in perm
        ]
    )
    full = tags.repeat(6, axis=0)
    full[full == 1] = np.tile(np.array(perm).ravel(), len(tags))
    assert np.array_equal(flux(full), f.repeat(6, axis=0))
    ind = {tuple(row): i for i, row in enumerate(full)}
    assert len(ind) == 5040
    lift = coo_matrix(
        (np.tile(signs, len(tags)), (np.arange(len(full)), np.arange(len(full)) // 6)),
        shape=(len(full), len(tags)),
    ).tocsr()
    result = 0 * lift
    for i, j in EDGES:
        new = full.copy()
        new[:, [i, j]] = full[:, [j, i]]
        order = [ind[tuple(row)] for row in new]
        value = 1 + 16 * ((full[:, i] == 0) ^ (full[:, j] == 0))
        result += diags(value, dtype=int) @ lift - lift[order]
    assert (result - lift @ h2).nnz == 0
    # Compare with the independent four-holder calculation, including
    # the scalar price of exposing the six outer contacts.
    sub = h2.toarray()[np.ix_(lines[0], lines[0])] / 2
    shift = 3 if medium == 4 else 51
    assert np.allclose(
        np.linalg.eigvalsh(sub) - shift, projective_line(np.zeros(9), 0)[0]
    )


def area_control(geometry, level, full=False):
    """Empty the source, store the same mean electric energy in a disjoint cycle."""
    graph, _, enrollment = chart.archive(level)
    if full:
        enrollment = np.ones_like(enrollment)
    adj = chart.enroll_graph(graph, enrollment)
    network = nx.from_scipy_sparse_array(adj)
    near, far = geometry["negative"], geometry["reverse_negative"]
    loads = [(near, -3), *((v, 1) for v in geometry["positive_tips"])]
    reverse = [(far, -3), *((v, 1) for v in geometry["reverse_positive_tips"])]
    phi = chart.potentials(adj, (near, far), loads)
    v = chart.potentials(adj, (near, far), reverse)
    edges = np.array(sorted(network.edges))

    def norm2(voltage):
        return ((voltage[edges[:, 0]] - voltage[edges[:, 1]]) ** 2).sum()

    target = norm2(phi)
    assert abs(target - norm2(v)) < 1e-9
    forbidden = {x for row in geometry["probes"] for x in row["addresses"]}
    assert not forbidden.intersection(x for x, _ in loads + reverse)
    forbidden.update(x for x, _ in loads + reverse)
    # Shortest cycle discovered by the deterministic ascending edge scan.
    clean = network.copy()
    clean.remove_nodes_from(forbidden)
    for a, b in sorted(clean.edges):
        clean.remove_edge(a, b)
        if nx.has_path(clean, a, b):
            loop = nx.shortest_path(clean, a, b)
            break
    else:
        raise ValueError("No separate circuit on the sphere")
    n = int(np.sqrt(target / len(loop)))
    weight = (target / len(loop) - n * n) / (2 * n + 1)
    assert 0 <= weight <= 1
    energy = 0.0
    for turns, p in ((n, 1 - weight), (n + 1, weight)):
        charges = np.zeros(len(graph))
        for a, b in zip(loop, loop[1:] + loop[:1]):
            assert network.has_edge(a, b)
            charges[a] += turns
            charges[b] -= turns
            energy += p * turns**2
        assert np.max(abs(charges)) == 0
    assert abs(target - energy) < 1e-9
    zero = detect(dict(geometry["probes"][0], flux=[0.0] * 9))
    assert all(o["calibrated"] == o["work"] == 0 for o in zero.values())
    return dict(
        norm_squared=round(float(target), 8),
        loop=list(map(int, loop)),
        low_turns=n,
        high_turn_weight=round(float(weight), 10),
        incoming_contrast=0,
        calibrated_contrast=0,
    )


def reverse(row):
    return dict(row, flux=[-x for x in row["flux"]])


def both(row, medium, rate):
    paths = [detect(r, medium, rate) for r in (row, reverse(row))]
    a, b = paths
    for i, j in (
        ("lower", "upper"),
        ("upper", "lower"),
        ("unread", "unread"),
        ("ground", "ground"),
    ):
        for key in ("raw", "calibrated", "work", "transverse", "force"):
            assert abs(a[i][key] + b[j][key]) < 1e-10
        assert abs(a[i]["raw"] - a[i]["polarization"] - a[i]["calibrated"]) < 1e-12
        assert np.max(abs(np.array(a[i]["polarimeter"]) - b[j]["polarimeter"])) < 1e-9
    return paths


def sphere_panel(rows, medium, rate):
    paths = [both(r, medium, rate) for r in rows]

    def positive(launch, reading):
        y = np.array([[arm[launch][reading] for arm in case] for case in paths])
        return [
            int(np.count_nonzero(y[:, 0] > 1e-11)),
            int(np.count_nonzero(y[:, 1] > 1e-11)),
            int(np.count_nonzero(y.min(axis=1) > 1e-11)),
        ]

    good = [
        row["center"]
        for row, pair in zip(rows, paths, strict=True)
        if all(a["lower"]["calibrated"] > 1e-11 for a in pair)
    ]
    excluded = [r["center"] for r in rows if r["center"] not in good]
    return dict(
        trees=len(rows),
        lower=positive("lower", "calibrated"),
        raw_lower=positive("lower", "raw"),
        upper=positive("upper", "calibrated"),
        ground=positive("ground", "calibrated"),
        unread=positive("unread", "calibrated"),
        nonpositive_lower_at_one_or_both=excluded,
    )


def pulse(row, medium, rate, mode="lower"):
    """All 840 final placements at each dwell. No final-state conditioning."""
    sys, M, g, choices = settings(row, medium, rate)
    line, density = choices[mode]
    calibrated = analyze(M, g, line, density)
    x = sys["coordinates"] @ M
    pos = x[:, :2] - x[:, 2:] @ np.array(calibrated["polarimeter"]).T
    values, basis = np.linalg.eigh(density)
    psi = line.mode @ (basis[:, values > 1e-9] * np.sqrt(values[values > 1e-9]))
    h = sys["H"] + diags(sys["coordinates"] @ g)

    def measure(t):
        a = expm_multiply(-1j * t * h, psi)
        p = (abs(a) ** 2).sum(axis=1)
        assert abs(p.sum() - 1) < 1e-11
        diff = p - (abs(psi) ** 2).sum(axis=1)
        return float(2 * (diff @ pos[:, 0]) / t**2)

    a, b = measure(1 / 32), measure(1 / 64)
    exact = calibrated["calibrated"]
    assert abs((4 * b - a) / 3 - exact) < (1e-8 if medium == 0 else 5e-10)
    # A separate impulse on the unforced line measures the kinetic
    # response without using the subsequent source or displacement.
    eps = 1 / 2048
    kicked = psi * np.exp(1j * eps * pos[:, 0, None])
    current = 2 * np.vdot(kicked, pos[:, 0, None] * (sys["H"] @ kicked)).imag
    inv = calibrated["mobility"][0][0]
    assert abs(current / eps - inv) < 1e-8
    return dict(
        acceleration=round(exact, 11),
        raw=round(calibrated["raw"], 11),
        transverse=round(calibrated["transverse"], 11),
        inverse_inertia=round(inv, 9),
        impulse_response=round(float(current / eps), 9),
        twice_shift_over_t_squared=[round(a, 11), round(b, 11)],
    )


def regular_limit(row, medium, rate, polarity):
    """Use only the leading two coefficients of the free-space potential."""
    xy = np.column_stack((row["inward"], row["transverse"]))
    k = -polarity * 3 * np.sqrt(3) / (2 * np.pi)
    field = [k * (xy[a, 0] - xy[b, 0]) for a, b in EDGES]
    _, M, g, choices = settings(dict(row, flux=field), medium, rate)
    selected = choices["lower"]
    uniform = analyze(M, g, *selected)
    assert abs(uniform["calibrated"]) < 1e-10
    # The uniform term selects the split line. It cannot supply a
    # calibrated force, even on the perturbed orientation.
    g[10:] = rate * k * (xy[:, 0] ** 2 - xy[:, 1] ** 2)
    estimate = analyze(M, g, *selected)
    return dict(
        lower_energy=round(uniform["work"], 11),
        acceleration=round(estimate["calibrated"], 11),
        transverse=round(estimate["transverse"], 11),
        force=round(estimate["force"], 11),
    )


def regular(rows, medium, rate):
    forecasts = [regular_limit(rows[-1], medium, rate, p) for p in (1, -1)]
    target = forecasts[0]["acceleration"]
    assert forecasts[1]["acceleration"] == target > 0
    measurements = []
    for row in rows:
        r = row["radius"]
        pair = both(row, medium, rate)
        z = [arm["lower"]["calibrated"] for arm in pair]
        assert min(z) > 0
        assert all(
            abs(arm[s]["calibrated"]) < 1e-11
            for s in ("ground", "unread")
            for arm in pair
        )
        measurements.append([r, *[round(a * r * r, 11) for a in z]])
    assert all(abs(x / target - 1) < 0.004 for x in measurements[-1][1:])
    return dict(
        prediction_by_polarity=forecasts, radius_and_scaled_acceleration=measurements
    )


def result():
    assert __debug__
    for medium in (0, 4):
        labeled_check(medium)
    data = chart.all_probes()
    assert data["level"] == 4 and data["seed"] == 2026120113
    assert [tuple(edge) for edge in data["edges"]] == list(EDGES)
    panel = {
        "registered4": data["registered"],
        "full4": data["full"],
        "registered3": chart.sphere(*chart.archive(3), level=3, limit=10),
    }
    controls = {k: area_control(v, int(k[-1]), k == "full4") for k, v in panel.items()}
    runs = []
    for medium, gain in ((4, 18), (4, 36), (0, 18), (0, 36)):
        rate = 1 / gain
        system = instrument(medium, rate)
        spheres = {k: sphere_panel(v["probes"], medium, rate) for k, v in panel.items()}
        paths = regular(data["regular"], medium, rate)
        first = panel["registered4"]["probes"][0]
        pulses = {
            str(r.get("center", "regular_8")): [
                pulse(w, medium, rate) for w in (r, reverse(r))
            ]
            for r in (first, next(u for u in data["regular"] if u["radius"] == 8))
        }
        runs.append(
            dict(
                medium=medium,
                gain_denominator=gain,
                doublet_index=system["index"],
                eigenvalue=round(system["doublet"].energy, 10),
                gap=round(float(system["gap"]), 10),
                pulses=pulses,
                spheres=spheres,
                regular=paths,
            )
        )
    m = (RUNS / "manifest.json").read_bytes()
    entry = json.loads(m)
    assert entry["release"] == "20261203-electric-seams-v1"
    records = {
        str(x["level"]): x["archive_sha256"]
        for x in entry["runs"]
        if x["level"] in (3, 4) and x["seed"] == 2026120113
    }
    return dict(
        release=entry["release"],
        manifest_sha256=sha256(m).hexdigest(),
        archive_sha256=records,
        polarity_order=["negative_near", "positive_near", "both"],
        controls=controls,
        releases=runs,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    record = result()
    if args.verify:
        if not matches(HERE / "result.json", record):
            raise ValueError("Changed electric release records")
        print(
            "Verified neutral free releases, impulse calibrations and source controls."
        )
    else:
        print(json.dumps(record, indent=2))
