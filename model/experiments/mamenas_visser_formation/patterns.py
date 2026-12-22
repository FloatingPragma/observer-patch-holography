"""Catalogue shared detector readings by defect shape, site, time and native separation."""

import argparse
from collections import deque
import json
from pathlib import Path

import numpy as np
from model.executable_model import cell, rotations
from .reader import read
from .summarize import LEVELS

COLUMNS = [
    "port_records",
    "both_at_first_internal_cut",
    "both_at_second_internal_cut",
    "both_at_both_internal_cuts",
]
SKY = [
    "cells",
    "singletons",
    "both_internal_1",
    "both_internal_2",
    "both_gateway_1",
    "both_gateway_2",
]


def chart(folder):
    cfg = json.loads((folder / "protocol.json").read_text())
    turns = np.array(rotations())
    words = np.arange(4096)
    bits = (words[:, None] >> np.arange(12)) & 1
    images = bits @ (1 << turns).T
    canonical = images.min(axis=1)
    reps, shape = np.unique(canonical, return_inverse=True)
    role = np.empty((4096, 12), dtype="<u2")
    for w in words:
        role[w] = 12 * shape[w] + turns[images[w] == canonical[w]].min(axis=0)
    board = cell()
    dist = np.full((12, 12), 12, dtype=np.uint8)
    for p in range(12):
        dist[p, p] = 0
        queue = deque([p])
        while queue:
            q = queue.popleft()
            for k in board.neighbours[q]:
                if dist[p, k] > dist[p, q] + 1:
                    dist[p, k] = dist[p, q] + 1
                    queue.append(k)
    if not np.all(np.bincount(dist.ravel()) == [12, 60, 60, 12]):
        raise ArithmeticError("Cell distance shells")
    root = np.stack(
        (cfg["root_neighbor"], cfg["root_reciprocal_slot"]), axis=-1
    ).astype("u1")
    return reps, shape, role, dist, root


def layout(folder):
    _, shape, role, dist, root = chart(folder)
    with (folder / "pattern_layout.bin").open("xb") as f:
        for x in (root, shape.astype("u1"), role, dist):
            f.write(x.tobytes())


def counts(folder, level):
    dims = ((1152, 4), (96, 4), (96, 2, 16), (1280, 6), (1280, 288, 2))
    raw = np.fromfile(folder / f"L{level}.patterns.bin", dtype="<u8")
    if raw.size != sum(np.prod(shape) for shape in dims):
        raise ValueError("Truncated pattern census")
    split = np.split(raw, np.cumsum([np.prod(d) for d in dims[:-1]]))
    return tuple(a.reshape(d) for a, d in zip(split, dims, strict=True))


def small_check(folder, level, shape, role, distance):
    raw = counts(folder, level)
    sites, lag, gates, sky, types = (np.zeros_like(a) for a in raw)
    logs = [read(folder, level, i) for i in range(20 * 4**level)]
    hit = np.array(
        [
            [
                [
                    a and b
                    for a, b in zip(
                        rec["internal_reader_A"], rec["internal_reader_B"], strict=True
                    )
                ]
                for rec in (r, r["second_sweep"])
            ]
            for r in logs
        ],
        dtype=int,
    )
    for c, r in enumerate(logs):
        w = sum(b << p for p, b in enumerate(r["first_sectors"]))
        s = shape[w]
        a, b = hit[c]
        region = sky[c]
        region[:4] += np.array([1, w.bit_count() == 1, sum(a), sum(b)], dtype=np.uint64)
        for p in range(12):
            sites[role[w, p]] += np.array([1, a[p], b[p], a[p] & b[p]], dtype=np.uint64)
        for p in np.flatnonzero(a):
            for q in np.flatnonzero(b):
                lag[s, distance[p, q]] += 1
        for j, entry in enumerate(r["external"]):
            p, q, g = entry["port"], entry["peer_port"], entry["peer_cell"]
            diff = r["first_sectors"][p] ^ logs[g]["first_sectors"][q]
            for t, e in enumerate((entry, r["second_sweep"]["external"][j])):
                late = all(e["readers_after_visit_4"])
                gates[
                    s, t, 8 * diff + 4 * hit[g, t, q] + 2 * hit[c, t, p] + int(late)
                ] += 1
                region[4 + t] += int(late)
                if t == 1:
                    types[c, 2 * (12 * p + q) + int(c > g), 0] += 1
                    types[c, 2 * (12 * p + q) + int(c > g), 1] += int(late)
    if not all(
        np.array_equal(a, b)
        for a, b in zip((sites, lag, gates, sky, types), raw, strict=True)
    ):
        raise ArithmeticError(
            "Different pattern counts from independently decoded observer histories"
        )


def neighbor_response(g):
    g = g.reshape(2, 2, 2, 2)
    # Filter on the receiving port having no initial coincidence.
    return [
        [
            {"later_both": int(g[d, n, 0, 1]), "eligible": int(g[d, n, 0].sum())}
            for n in range(2)
        ]
        for d in range(2)
    ]


def report(folder):
    reps, shape, role, dist, _ = chart(folder)
    for level in (0, 1, 2):
        small_check(folder, level, shape, role, dist)
    labels = [
        {
            "word": format(int(w), "012b")[::-1],
            "marked_ports": int(w).bit_count(),
            "orbit_size": int((shape == i).sum()),
            "levels": {},
        }
        for i, w in enumerate(reps)
    ]
    levels = {}
    training = None
    prediction = {}
    for level in LEVELS:
        sites, lag, gates, sky, types = counts(folder, level)
        n = 20 * 4**level
        audit = json.loads((folder / f"L{level}.audit.json").read_text())
        follow = json.loads((folder / f"L{level}.audit2.json").read_text())
        site_totals = sites.sum(axis=0).tolist()
        if site_totals != [
            12 * n,
            audit["internal_meters"][2],
            follow["internal_meters"][2],
            follow["internal_both_labs_both_sweeps"],
        ]:
            raise ArithmeticError("Role totals differ from the full raw census")
        region = sky[: 20 * 4 ** min(3, level)]
        if [int(x) for x in region.sum(axis=0)[[0, 2, 3, 4, 5]]] != [
            n,
            *site_totals[1:3],
            audit["gateway_after_4"][2],
            follow["gateway_after_4"][2],
        ]:
            raise ArithmeticError("Regional chart disagrees with both readers")
        if not np.all(gates.sum(axis=(0, 2)) == 3 * n):
            raise ArithmeticError("Missing gateway records")
        for i, w in enumerate(reps):
            bysite = sites[12 * i : 12 * i + 12]
            cells = int(bysite[:, 0].sum()) // 12
            role_rows = {}
            for p in sorted(set((role[int(w)] % 12).tolist())):
                orbit_sites = np.flatnonzero((role[int(w)] % 12) == p).tolist()
                role_rows[",".join(map(str, orbit_sites))] = bysite[p].tolist()
            labels[i]["levels"][str(level)] = dict(
                cells=cells,
                port_orbits=role_rows,
                ordered_internal_lag_counts=lag[i].tolist(),
                gateway_contingency=gates[i].tolist(),
            )
        if not np.array_equal(
            types.sum(axis=1)[:, 0], 3 * sky[:, 0]
        ) or not np.array_equal(types.sum(axis=1)[:, 1], sky[:, 5]):
            raise ArithmeticError(
                "Gateway address groups differ from measured regional totals"
            )
        if level == 12:
            training = types.sum(axis=0)
        if level == 13:
            measured = training[:, 0] > 0
            frequency = np.divide(
                training[:, 1], training[:, 0], out=np.zeros(288), where=measured
            )
            opportunities = types[:, :, 0].sum(axis=1)
            missing = types[:, ~measured, 0].sum(axis=1)
            lower = (types[:, :, 0] @ frequency) / opportunities
            upper = lower + missing / opportunities
            observed = sky[:, 5] / (3 * sky[:, 0])
            flat = training[:, 1].sum() / training[:, 0].sum()

            def error(diff):
                return float(np.sqrt(np.mean(diff**2)))

            prediction = dict(
                training_level=12,
                test_level=13,
                groups="lower/upper endpoint and both booked port labels",
                L12_group_counts_exposures_and_both=training.tolist(),
                uncalibrated_endpoints=int(missing.sum()),
                observed_region_fraction=observed.tolist(),
                predicted_lower=lower.tolist(),
                predicted_upper=upper.tolist(),
                flat_rate=float(flat),
                flat_region_RMSE=error(observed - flat),
                region_RMSE_to_calibrated_interval=error(
                    np.maximum(np.maximum(lower - observed, observed - upper), 0)
                ),
            )
        levels[str(level)] = dict(
            cells=n,
            distance_pair_counts=lag.sum(axis=0).tolist(),
            pair_opportunities=[n * k for k in (12, 60, 60, 12)],
            gateway_early_to_late=[
                neighbor_response(gates.sum(axis=0)[t]) for t in range(2)
            ],
            sky_depth=min(3, level),
            sky=region.tolist(),
        )
    return dict(
        schema="oph.mamenas_visser.record_patterns.v1",
        port_orbit_columns=COLUMNS,
        gateway_contingency_index="8*(unlike sectors)+4*(neighbor early both)+2*(local early both)+(local late both)",
        gateway_early_to_late_axes=[
            "sweep",
            "unlike sectors (0,1)",
            "neighbor early both (0,1); receiving port early both=0",
        ],
        sky_columns=SKY,
        small_independent_record_checks=[0, 1, 2],
        levels=levels,
        shapes=labels,
        gateway_address_prediction=prediction,
    )


def write_catalogue(folder, data):
    lines = [
        "# Sector defects and polarization readings",
        "",
        "The table includes every shape recorded on the level-13 sphere. Port zero is the leftmost bit in the representative word. Two readers each test a separate stock at the same public history. A coincidence means both click. Each percentage pools the indicated ports over the observed orientations of the word. The final column conditions on both readers clicking at that same address at the first internal cut.",
        "",
        "The machine catalogue includes all six depths, the sites related by rotations preserving each word, both sweeps and the contingency tables at neighboring cells. [All measured counts](patterns.json) · [Formation experiment](README.md) · [Spatial map](RECORD_MAP.png)",
        "",
        "| Marked ports | Representative | Cells | Marked port, first cut | Marked port, second cut | Unmarked port, second cut | Recurrence given first coincidence |",
        "| ---: | --- | ---: | ---: | ---: | ---: | ---: |",
    ]

    def percent(n, total):
        return f"{100 * n / total:.2f}%" if total else "—"

    for shape in sorted(
        data["shapes"], key=lambda s: (s["marked_ports"], int(s["word"][::-1], 2))
    ):
        row = shape["levels"]["13"]
        totals = np.zeros((2, 4), dtype=np.int64)
        for orbit, counts in row["port_orbits"].items():
            p = int(orbit.split(",")[0])
            totals[int(shape["word"][p])] += counts
        off, on = totals
        cells = row["cells"]
        measures = [
            percent(on[1], on[0]),
            percent(on[2], on[0]),
            percent(off[2], off[0]),
            percent(on[3] + off[3], on[1] + off[1]),
        ]
        lines.append(
            "| "
            + " | ".join(
                [
                    str(shape["marked_ports"]),
                    "`" + shape["word"] + "`",
                    f"{cells:,}",
                    *measures,
                ]
            )
            + " |"
        )
    (folder / "DEFECT_READOUTS.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("--layout", action="store_true")
    a = ap.parse_args()
    if a.layout:
        layout(a.folder)
    else:
        data = report(a.folder)
        with (a.folder / "patterns.json").open("w") as f:
            json.dump(data, f, separators=(",", ":"))
        write_catalogue(a.folder, data)
