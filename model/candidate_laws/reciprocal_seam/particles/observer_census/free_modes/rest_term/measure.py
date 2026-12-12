"""Infer temporal curvature before comparing the restoring operator with geometry."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
import sympy as sy

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3] / "openwave/row_02/field_mass")]
import audit as echo  # noqa: E402
from modes import X, field, launch, need, temporal  # noqa: E402

FACES = 27
PREFIX = 4 * FACES - 1
STEPS = 60


def checksum(b):
    return sha256(b).hexdigest()


def spectrum(samples, scale=9):
    """Measure the polynomial of scale times the second difference at a central record."""
    seq = list(samples[:PREFIX])
    need(len(seq) == PREFIX, "Short record")
    moments = []
    while seq:
        moments.append(seq[len(seq) // 2])
        seq = [
            2 * scale * seq[i] - seq[i + 1] - scale**2 * seq[i - 1]
            for i in range(1, len(seq) - 1)
        ]
    h = sy.Matrix(FACES, FACES + 1, lambda i, j: moments[i + j])
    reduced, pivots = h.rref()
    d = len(pivots)
    if d < 2:
        raise ValueError("Fewer than two rates")
    need(pivots == tuple(range(d)), "No leading Hankel section")
    p = sy.Poly.from_list([1] + [-reduced[i, d] for i in reversed(range(d))], X)
    need(
        all(
            sum(c * moments[t + d - j] for j, c in enumerate(p.all_coeffs())) == 0
            for t in range(len(moments) - d)
        ),
        "Temporal moments",
    )
    return p


def affine(geometry, measured, scale=9):
    d = geometry.degree()
    need(d == measured.degree() and d >= 2, "Incomplete calibration")

    def stats(p):
        _, m, n = p.all_coeffs()[:3]
        return -m / d, (m * m - 2 * n) / d - (m / d) ** 2

    gx, gv = stats(geometry)
    tx, tv = stats(measured)
    need(gv > 0 and tv > 0, "Unresolved spread")
    gain = sy.sqrt(tv / gv)
    shift = tx - gain * gx
    test = sy.Poly(gain**d * geometry.as_expr().subs(X, (X - shift) / gain), X)
    need(test == measured, "Non-affine spectrum")
    return gain / scale, shift / scale


def predict(trace, coeffs, prefix):
    # All predicted values are exact. Stop on the first mismatch.
    known = list(trace[:prefix])
    for n in range(prefix, len(trace)):
        known.append(-sum(c * known[n - j] for j, c in enumerate(coeffs[1:], 1)))
        need(known[-1] == trace[n], f"Prediction failed at sample {n + 1}")
    return len(trace) - prefix


def archived(chart, read, c, g, old, z):
    echo.geometry(chart)
    near, far = echo.increments(read("ticks.ndjson"), chart["ticks"])
    for row, lam in zip(z, (6, 7), strict=True):
        need(
            np.array_equal(g @ row, lam * row) and not (c[old] @ row).any(),
            "Tap visibility",
        )
    geom = sy.Matrix(g.tolist())
    chi = sy.Poly(geom.charpoly(X).as_expr(), X)
    spatial = chi.exquo(sy.Poly((X - 6) * (X - 7), X))
    need(chi.sqf_part() == chi and spatial.is_irreducible, "Spatial support")
    # Each nonzero rational listener annihilating both exceptional directions
    # sees all roots of the degree-25 irreducible factor.
    need(all(c[i].any() for i in old), "Inactive tap")
    measured = spectrum(near[1:])
    a, mu = affine(spatial, measured)
    coeffs = temporal(measured)
    nheld = predict(near[1:], coeffs, PREFIX)
    fheld = predict(far[1:], coeffs, len(coeffs) - 1)
    # Independent echo inverse allows an unrelated coefficient for exposed sides.
    alpha, beta, gap = echo.infer(near, far)
    need((a, a, mu) == (alpha, beta, gap), "Boundary inference")
    echo.predict(near, far, alpha, beta, gap)
    receipt = dict(
        propagation=str(a),
        rest_term=str(mu),
        side=str(beta),
        visible=measured.degree(),
        prefix=PREFIX,
        near_held=nheld,
        far_initial=len(coeffs) - 1,
        far_held=fheld,
        errors=0,
        echo_held=len(far) - 7,
        temporal_polynomial=list(map(str, measured.all_coeffs())),
        listeners=chart["receivers_by_offset"],
    )
    return (
        receipt,
        spatial,
        np.array([-np.array(near, dtype=object), far], dtype=object),
    )


def decoder(U):
    # U contains the integer numerators of the measured circuit sums at 9^n.
    return 18 * U[1:-1] - 81 * U[:-2] - U[2:]


def reconstruct(U):
    left = sy.Matrix(U[1 : FACES + 1].T.tolist())
    right = sy.Matrix(decoder(U)[:FACES].T.tolist())
    return right * left.inv(method="DM")


def panel(g, c, edges, faces, opening, old, z, collider, trace):
    ctrl = json.loads((HERE.parent / "changed.json").read_text())
    need(ctrl["manifest_sha256"] == field.MANIFEST, "Joint opening")
    additions = ctrl["trials"]["joint"]["seam_additions"]
    need(
        additions == [14, 91] and [r["nonzero"] for r in ctrl["contacts"]] == [-3, -3],
        "Launch",
    )
    delta = np.zeros_like(opening)
    delta[additions] = -3
    kernel, r = launch(
        collider, edges, faces, opening, {"reference": delta * 0, "joint": delta}, STEPS
    )
    need(
        np.array_equal(
            field.increments(r["reference"])[:, old].T, trace[:, 1 : STEPS + 1]
        ),
        "Timeline",
    )
    reference = r["reference"] @ c
    joint = r["joint"] @ c
    need(not (reference @ z.T).any(), "Hidden channel excited")
    rank = len(sy.Matrix(reference[1 : FACES + 1].tolist()).rref()[1])
    need(rank == 25, "Archive span")
    measured = reconstruct(joint)
    need(measured == sy.Matrix(g.tolist()), "Reconstructed operator")
    # Forecast joint records beyond the identification window and all
    # reference records beyond their first two entries.
    for records, limit in [(joint, FACES + 2), (reference, 2)]:
        forecast = advance(
            records[:limit], np.array(measured.tolist(), dtype=object), len(records)
        )
        need(np.array_equal(forecast, records), "Withheld circuit sums")
    held = (len(joint) - FACES - 2 + len(reference) - 2) * FACES
    return (
        dict(
            reference_rank=rank,
            joint_rank=measured.rows,
            held=held,
            errors=0,
            joint_held=(len(joint) - FACES - 2) * FACES,
            reference_held=(len(reference) - 2) * FACES,
            steps=STEPS,
            operator_entries=measured.rows**2,
            circuit_offsets=faces,
            opening_additions=additions,
            collider_sha256=kernel,
            turns_sha256={
                k: checksum(json.dumps(v.tolist()).encode())
                for k, v in [("reference", reference), ("joint", joint)]
            },
        ),
        reference,
        joint,
    )


def advance(start, operator, records):
    out = list(start)
    while len(out) < records:
        out.append(18 * out[-1] - operator @ out[-1] - 81 * out[-2])
    return np.array(out, dtype=object)


def controls(c, g, spatial, old, opening, ref, joint):
    # Scalar changed laws on the same circuit coordinates, using the same
    # aperture and the reference's initial measured seam increment.
    tests = {}
    for name, a, mu in [("shift", 1, 1), ("speed", 2, 0)]:
        changed = a * g + mu * np.identity(FACES, dtype=object)
        seq = advance(
            [np.zeros(FACES, dtype=object), -c.T @ opening], changed, PREFIX + 1
        )
        val = affine(spatial, spectrum((seq[1:] @ c[old[0]]).tolist()))
        need(val == (sy.Rational(a, 9), sy.Rational(mu, 9)), "Injected term")
        tests[name] = dict(propagation=str(val[0]), rest_term=str(val[1]))
    for start in [0, 1]:
        q = [0, start]
        while len(q) <= PREFIX:
            q.append(12 * q[-1] - 81 * q[-2])
        try:
            spectrum(q[1:])
        except ValueError as e:
            need(str(e) == "Fewer than two rates", "Wrong rejection")
        else:
            raise ValueError("Underdetermined trace accepted")
    # Add a local restoring term on isolated face 2. Its six seams are
    # outside Near and Far. No information about this term exists at baseline.
    other = g.copy()
    other[2, 2] += 2
    need(np.array_equal(advance(ref[:2], other, len(ref)), ref), "Reference changed")
    new = advance(joint[:2], other, len(joint))
    need(reconstruct(new) == sy.Matrix(other.tolist()), "Hidden term not recovered")
    need(
        np.array_equal(np.delete(new, 2, axis=1), np.delete(joint, 2, axis=1)),
        "Leakage",
    )
    need(new[2, 2] != joint[2, 2], "No hidden control")
    tests.update(
        single_rate_rejected=True,
        silent_rejected=True,
        hidden_face=2,
        hidden_shift="2/9",
        hidden_reference_errors=0,
        joint_second=str(sy.Rational(joint[2, 2], 81)),
        shifted_second=str(sy.Rational(new[2, 2], 81)),
    )
    return tests


def execute(root, collider):
    run, m, read = field.load(root)
    e, f, o, c = field.incidence(m)
    old, _, z, _ = field.listeners(m, e, c)
    g = c.T @ c
    a, geom, trace = archived(m, read, c, g, old, z)
    p, ref, joint = panel(g, c, e, f, o, old, z, collider, trace)
    t = controls(c, g, geom, old, o, ref, joint)
    return dict(
        schema="oph.observer-census.aperture-rest-term.v1",
        run=run["run"],
        release=run["release"],
        manifest_sha256=field.MANIFEST,
        chart_sha256=run["files"][run["face_field_manifest"]]["sha256"],
        trace_sha256=m["files"]["ticks.ndjson"]["sha256"],
        archive=a,
        panel=p,
        controls=t,
    ), dict(reference=ref.tolist(), joint=joint.tolist())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=field.MOUNT)
    cli.add_argument("--collider", type=Path, default=field.COLLIDER)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result, panel_data = execute(args.archive, args.collider)
    raw = (
        "{\n"
        + ",\n".join(
            '"'
            + name
            + '":[\n'
            + ",\n".join(json.dumps([str(x) for x in row]) for row in rows)
            + "\n]"
            for name, rows in panel_data.items()
        )
        + "\n}\n"
    )
    samples = HERE / "circulations.json"
    if args.verify:
        need(samples.read_text() == raw, "Circulations changed")
    else:
        samples.write_text(raw)

    data = json.dumps(result, indent=2, allow_nan=False) + "\n"
    path = HERE / "readings.json"
    if args.verify:
        need(path.read_text() == data, "Receipt changed")
    else:
        path.write_text(data)
    print(result["archive"], result["panel"]["held"], result["controls"])
