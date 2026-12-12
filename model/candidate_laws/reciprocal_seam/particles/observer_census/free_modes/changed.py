"""Controlled changes of primary loads at fixed enrollment on the same aperture."""

import argparse
from fractions import Fraction
import hashlib
import json
import struct
from pathlib import Path
import numpy as np
import sympy as sy
from modes import HERE, X, PREFIX, field, launch, measure
from preparations import need, material, draws, digest


def single(seed, shot, key):
    trial = 0
    while True:
        d = b"reciprocal-seam-electric-stock\0" + struct.pack(
            "<4Q", seed, shot, key, trial
        )
        b = hashlib.sha256(d).digest()[0]
        if b < 255:
            return (1, 1, 1, 0, -3)[b % 5]
        trial += 1


def panel(ldc, edges, faces, opening, seed, c):
    # Park a single at every other owner. Orient the extreme pair so
    # that the lower address changes charge at the chosen common shot.
    orientation = []
    changes = {}
    for i, pair in enumerate(edges):
        src = {"owners": pair, "before": 0}
        vacancy_first = next(draws(seed, 0, [src])) == -3
        src["before"] = 0 if vacancy_first else -3
        orientation.append(0 if vacancy_first else 2)
        delta = next(draws(seed, 0, [src]))
        need(abs(delta) == 3, "Unresolved target")
        changes[str(i)] = -opening
        changes[str(i)][i] += delta
    _, data = launch(ldc, edges, faces, opening, changes, 1)
    measured = np.column_stack(
        [field.increments(data[str(i)])[0] for i in range(len(edges))]
    )
    signed = np.array([-3 if x == 0 else 3 for x in orientation], dtype=object)
    need(np.array_equal(measured, -(c @ c.T) * signed), "Single seam response")
    rank = len(sy.Matrix(measured.tolist()).rref()[1])
    need(rank == 27, "Incomplete field span")
    return dict(
        trials=len(edges),
        shot=0,
        lower_endpoint_load=orientation,
        first_increment_rank=rank,
        changing=int(measured.any(axis=0).astype(bool).sum()),
    )


def audit(root, ldc):
    run, m, _ = field.load(root)
    edges, faces, opening, c = field.incidence(m)
    old, new, z, _ = field.listeners(m, edges, c)
    added = []
    sources = material(root, run, edges, opening, added)
    seed = m["seed"]
    need(
        [a["changed"] for a in added] == [1597173337, 1597173435]
        and len({j for a in added for j in a["owners"]}) == 4,
        "Intervention identity",
    )
    for shot in (0, 829):
        need(
            list(draws(seed, shot, sources)) == [s["archived"] for s in sources],
            "Reference",
        )
        need(list(draws(seed, shot, added)) == [-3, -3], "Trial")
    for a in added:
        need(
            a["original_charge"] == single(seed, 0, a["changed"]), "Single calibration"
        )
        a["matched_charge"] = single(seed, 829, a["changed"])
        need(a["matched_charge"] == (0 if a["target"] == 0 else -3), "Matched charge")
    tests = {}
    for name, selected in (
        ("reference", []),
        ("minus", added[:1]),
        ("plus", added[1:]),
        ("joint", added),
    ):
        tests[name] = np.zeros_like(opening)
        for src in selected:
            tests[name][src["edge"]] = -3
    kernel, data = launch(ldc, edges, faces, opening, tests, PREFIX)
    g = c.T @ c
    chi = sy.Poly(sy.Matrix(g.tolist()).charpoly(X).as_expr(), X)
    receipts = {}
    for name, delta in tests.items():
        rows = field.increments(data[name])
        first = -c.T @ (opening + delta)
        q = first
        prev = q * 0
        for t, row in enumerate(rows):
            need(np.array_equal(row, c @ q), f"Step {name} {t}")
            q, prev = 18 * q - g @ q - 81 * prev, q
        recovered = sy.Poly(1, X)
        degrees = []
        for i in old + new:
            y = rows[:, i]
            p = measure(y) if any(y) else sy.Poly(1, X)
            recovered = sy.lcm(recovered, p)
            degrees.append(p.degree())
        projection = z @ first
        missing = sy.Poly(1, X)
        for x, value in zip((6, 7), projection, strict=True):
            if not value:
                missing *= sy.Poly(X - x, X)
        need(chi == missing * recovered, "Missing frequency")
        diff = rows - field.increments(data["reference"])
        receipts[name] = dict(
            seam_additions=[int(x) for x in np.flatnonzero(delta)],
            projections=list(projection),
            degrees=degrees,
            frequencies=recovered.degree(),
            first_increment_contrast=[str(Fraction(diff[0, i], 9)) for i in old + new],
        )
    need(
        [r["frequencies"] for r in receipts.values()] == [25, 26, 26, 27],
        "Incomplete joint test",
    )
    return dict(
        schema="oph.observer-census.changed-openings.v1",
        run=run["run"],
        release=run["release"],
        manifest_sha256=field.MANIFEST,
        native_kernel_sha256=run["native_kernel_sha256"],
        electric_kernel_sha256=run["electric_kernel_sha256"],
        collider_sha256=kernel,
        modes_sha256=digest(HERE / "modes.json"),
        seed=seed,
        shots=[0, 829],
        charge_matched_shot=829,
        contacts=added,
        listeners=["near", "far", "isolated", "connected"],
        samples=PREFIX,
        trials=receipts,
        panel=panel(ldc, edges, faces, opening, seed, c),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=field.MOUNT)
    parser.add_argument("--collider", type=Path, default=field.COLLIDER)
    parser.add_argument("--verify", action="store_true")
    opt = parser.parse_args()
    result = audit(opt.archive, opt.collider)
    data = json.dumps(result, indent=2, allow_nan=False) + "\n"
    out = HERE / "changed.json"
    if opt.verify:
        need(data == out.read_text(), "Receipt mismatch")
    else:
        out.write_text(data)
    print(result["trials"], result["panel"]["first_increment_rank"])
