"""Recalculate the row headlines from saved counts without running an acquisition."""

import json
import math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE / (name + ".json")).read_text())


def edge_axes():
    g = (1 + math.sqrt(5)) / 2
    ports = np.array(
        [
            (0, 1, g),
            (1, g, 0),
            (-1, -g, 0),
            (0, -1, -g),
            (1, -g, 0),
            (g, 0, 1),
            (-g, 0, -1),
            (-1, g, 0),
            (0, 1, -g),
            (g, 0, -1),
            (-g, 0, 1),
            (0, -1, g),
        ]
    )
    edges = [
        (i, j)
        for i in range(12)
        for j in range(i + 1, 12)
        if abs(np.linalg.norm(ports[i] - ports[j]) - 2) < 1e-12
    ]
    axes = {}
    for i, j in edges:
        raw = -(math.sqrt(2) * (ports[i] + ports[j]) + np.cross(ports[i], ports[j]))
        axes[i, j] = raw / np.linalg.norm(raw)
        if (i, j) == (0, 1):
            axis = axes[i, j]
            angle = math.pi * np.linalg.norm(raw) / 20
            a, b, c = axis
            skew = np.array([[0, -c, b], [c, 0, -a], [-b, a, 0]])
            turn = (
                np.eye(3)
                + math.sin(angle) * skew
                + (1 - math.cos(angle)) * (skew @ skew)
            )
    return turn, axes


def coefficients(site, vector, axes):
    projectors = [np.eye(3)] + [
        np.outer(v, v) for edge, v in axes.items() if site in edge
    ]
    co, *_ = np.linalg.lstsq(
        np.stack(projectors).reshape(6, 9).T,
        np.outer(vector, vector).ravel(),
        rcond=None,
    )
    return np.stack([co, np.eye(6)[0] - co])


def dark():
    d = read("heralded-balance")
    fine = [np.array(a["terminal_detections_by_word"]) for a in d["direct"]]
    mask = np.array([[2 * (a != 0) + (b != 1) for b in range(3)] for a in range(3)])
    number = np.array([(fine[0][:, mask == i] > 0).sum() for i in range(4)]).reshape(
        2, 2
    )
    assert number.tolist() == [[16, 16], [16, 48]]
    r = number / number.sum()
    modular = np.log(np.outer(r.sum(axis=1), r.sum(axis=0)) / r)

    def expectation(x):
        return sum(x[:, mask == i].sum() * modular.flat[i] for i in range(4)) / x.sum()

    transfer = d["perturbations"][2] - d["perturbations"][1]
    direct = (expectation(fine[2]) - expectation(fine[1])) / transfer
    t, axes = edge_axes()
    columns = np.array(d["signed_spectral_counts_by_arm_word_count_setting_pair"])[
        :, :, :, :, 1, 1
    ]
    diff = (columns[1] - columns[0]) / (
        transfer * d["shots_per_conditional_spectral_bank"]
    )
    value = 0.0
    for h in range(5):
        u = np.linalg.matrix_power(t, h + 1)
        a = coefficients(0, u[:, 0], axes)
        b = coefficients(1, u[:, 1], axes)
        value += math.comb(4, h) / 16 * np.sum((a.T @ modular @ b) * diff[h])
    np.testing.assert_allclose(
        [
            direct,
            value,
            -sum(s * math.log(n) for s, n in zip([-1, 1, 1, -1], number.ravel())) / 3,
        ],
        [
            d["measured"]["connected"]["reading"],
            d["measured"]["paired_native_spectral_forecast"]["reading"],
            d["analytic_connected_entropy_slope"],
        ],
        rtol=0,
        atol=1e-11,
    )
    return direct, value


def remaining():
    w = read("weak-release")
    first = w["arms"][0]["cuts"][0]
    derivative = np.array(first["stratum_counts"]).sum(axis=0) / (
        2 * w["trials_per_first"]
    )
    np.testing.assert_allclose(
        derivative,
        first["polarization_response_per_source_probability"],
        atol=1e-11,
        rtol=0,
    )
    tracers = read("transported-probe")
    for arm in tracers["arms"]:
        for cut in arm["records"]:
            v = cut["full_detector_counts"]
            assert sum(v) == v[arm["launch"]] == tracers["screens_per_arm"]
    clocks = read("clock-transfer")
    ratio = []
    for arm in clocks["arms"]:
        if arm["source_z_probability"] == 0:
            continue
        small, large = arm["gated"][1]["gates"]
        ratio.append(
            (large["total_receiver_ticks"] - small["total_receiver_ticks"])
            / (
                clocks["trains_per_gate"]
                * (large["sender_ticks"] - small["sender_ticks"])
            )
        )
    capacity = read("horizon-records")
    assert all(
        b["outward_determinant"][0] * b["outward_determinant"][1] > 0
        for b in capacity["basis_certificate"]
    )
    assert all(
        row["decoded_basis_counts"][row["letter"]]
        == capacity["independent_copies_per_letter"]
        for row in capacity["messages"]
    )
    survey = read("galaxy-requirement")
    assert (
        sum(row["wide"]["outer_annulus_GM"][0] > 0 for row in survey["individual"])
        == 34
    )
    bao = read("expansion-shape")["simultaneous_tail_mc"]
    return (
        derivative.tolist(),
        ratio,
        sum(a["gateways"] for a in capacity["cut_census"]),
        bao["exceed"] / bao["draws"],
    )


if __name__ == "__main__":
    print("Independent modular readings", *[round(x, 8) for x in dark()])
    slopes, clocks, gates, tail = remaining()
    print("Weak shell derivatives", *[round(x, 6) for x in slopes])
    print("Reciprocal clock ratios", *[round(x, 6) for x in clocks])
    print("Gateways", gates, "DESI global tail", round(tail, 7))
