"""Identify all changing frequencies from reciprocal seam records on the parked aperture."""

import argparse
import json
from pathlib import Path
import subprocess
import sys
import mpmath as mp
import numpy as np
import sympy as sy
from preparations import material, need, witness

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "field"))
import detector as field  # noqa: E402

X = sy.Symbol("x")
PREFIX = 54


def coefficients(poly):
    return list(map(int, poly.all_coeffs()))


def measure(trace):
    # q[0]=0. Applying the temporal tridiagonal filter to successive
    # appointment differences evaluates one extra power of S on that record.
    a = list(trace[:PREFIX])
    moments = []
    while a:
        moments.append(a[0])
        a = [
            18 * a[i] - a[i + 1] - 81 * (a[i - 1] if i else 0)
            for i in range(len(a) - 1)
        ]
    h = sy.Matrix(27, 28, lambda i, j: moments[i + j])
    reduced, pivots = h.rref()
    d = len(pivots)
    need(pivots == tuple(range(d)) and 0 < d < 27, "Unexpected Hankel rank")
    p = sy.Poly.from_list(
        [1] + [-reduced[i, d] for i in reversed(range(d))], X, domain=sy.ZZ
    )
    need(
        all(
            sum(c * moments[t + d - j] for j, c in enumerate(coefficients(p))) == 0
            for t in range(len(moments) - d)
        ),
        "Moment mismatch",
    )
    return p


def temporal(p):
    # (-z)^d p(18-z-81/z). Multiply in Z[z] without negative powers.
    t = sy.Poly(1, X)
    for i, c in enumerate(coefficients(p)[1:], 1):
        t = t * sy.Poly(X**2 - 18 * X + 81, X) + sy.Poly(c * (-X) ** i, X)
    return coefficients(t)


def failures(trace, coeffs):
    return sum(
        sum(c * trace[n - i] for i, c in enumerate(coeffs)) != 0
        for n in range(PREFIX, len(trace))
    )


def archive(m, read):
    lines = read("ticks.ndjson").splitlines()
    need(len(lines) == m["ticks"] + 1, "Duration")
    changes = [[], []]
    prev = None
    for t, line in enumerate(lines):
        item = json.loads(line)
        need(item["tick"] == t, "Trace order")
        values = [int(v, 16) for v in item["outward_numerators_hex"]]
        need(
            len(values) == 2
            and values == [-int(v, 16) for v in item["peer_numerators_hex"]],
            "Reciprocity",
        )
        if prev is not None:
            for i in range(2):
                changes[i].append(values[i] - 9 * prev[i])
        prev = values
    p = measure(changes[0])
    need(measure(changes[1]) == p, "Listener disagreement")
    coeffs = temporal(p)
    need(not any(failures(y, coeffs) for y in changes), "Held trace failed")
    wrong = temporal(sy.Poly(p.as_expr().subs(X, X - 1), X))
    counts = [failures(y, wrong) for y in changes]
    need(min(counts) > 0, "Displaced-frequency control")
    return (
        p,
        changes,
        dict(
            increments_per_listener=PREFIX,
            held_per_listener=m["ticks"] - PREFIX,
            held_errors=[0, 0],
            shifted_by_one_errors=counts,
            scaled_temporal_recurrence=list(map(str, coeffs)),
        ),
    )


def launch(collider_path, edges, faces, opening, tests, steps):
    payload = dict(
        collider=str(collider_path),
        edges=edges,
        faces=faces,
        opening=opening.tolist(),
        steps=steps,
        tests={name: v.tolist() for name, v in tests.items()},
    )
    data = json.loads(
        subprocess.check_output(
            ["node", str(HERE.parent / "field/replay.mjs")],
            input=json.dumps(payload).encode(),
        )
    )
    return data["sha256"], {
        k: np.array([[int(i) for i in a] for a in v], dtype=object)
        for k, v in data["readings"].items()
    }


def collider(collider_path, edges, faces, C, opening, old, trace, sources, seen):
    # One closed impulse per face. Recover S directly from the first
    # increments of this complete calibration panel.
    def run(tests, steps):
        return launch(collider_path, edges, faces, opening, tests, steps)

    impulses = {str(i): C[:, i] for i in range(C.shape[1])}
    digest, bank = run({**impulses, "control": np.zeros_like(opening)}, 1)
    responses = np.column_stack(
        [
            field.increments(bank[str(i)])[0] - field.increments(bank["control"])[0]
            for i in range(C.shape[1])
        ]
    )
    rows = list(sy.Matrix(C.T.tolist()).rref()[1])
    # Recover the step solely from the panel of delivered increments.
    G = -sy.Matrix(C[rows].tolist()).inv() * sy.Matrix(responses[rows].tolist())
    g = np.array(G.tolist(), dtype=object)
    need(
        np.array_equal(responses, -C @ g) and np.array_equal(g, C.T @ C),
        "Impulse reconstruction",
    )
    z = np.zeros_like(opening)
    _, test = run(
        {"parked": z, "reverse": -2 * opening, "blank": -opening, "frozen": z}, PREFIX
    )
    actual = field.increments(test["parked"])
    need(
        np.array_equal(
            actual[:, old].T, np.array([v[:PREFIX] for v in trace], dtype=object)
        ),
        "Archive and panel",
    )
    need(
        np.array_equal(test["parked"], -test["reverse"])
        and not test["blank"].any()
        and not field.increments(test["frozen"]).any(),
        "Control",
    )
    first = -C.T @ opening
    past = np.zeros_like(first)
    for t, row in enumerate(actual):
        need(np.array_equal(C @ first, row), f"Predicted row {t}")
        past, first = first, 18 * first - g @ first - 81 * past
    # Replay every witnessed sharp opening and verify all 193 reciprocal
    # increments through the first sample that distinguishes them at Far.
    tests = {}
    for values, shot in seen.items():
        offset = -opening
        offset[[src["edge"] for src in sources]] += np.array(values, dtype=object)
        tests[str(shot)] = offset
    _, sharp = run(tests, 9)
    for name, offset in tests.items():
        current = -C.T @ (opening + offset)
        previous = np.zeros_like(current)
        for sample, measured in enumerate(field.increments(sharp[name]), 1):
            need(np.array_equal(C @ current, measured), f"Shot {name}, sample {sample}")
            previous, current = current, 18 * current - g @ current - 81 * previous
    return G, digest, rows


def poly_maps(rows, chi, G):
    # r_v(x) = v^T adj(xI-S) v from the exact expansion at infinity.
    power = rows.copy()
    moments = []
    for _ in range(G.rows):
        moments.append([sum(int(w) for w in col) for col in (rows * power)])
        power = power @ np.array(G.tolist(), dtype=object)
    h = coefficients(chi)
    out = []
    for v in zip(*moments, strict=True):
        coeff = [sum(v[j] * h[k - j] for j in range(k + 1)) for k in range(G.rows)]
        out.append(sy.Poly.from_list(coeff, X))
    return out


def spectral(G, C, opening, p, listeners, source_rows):
    chi = sy.Poly(G.charpoly(X).as_expr(), X)
    factors = sy.factor_list(chi)[1]
    need(
        chi.sqf_part() == chi
        and chi == p * sy.Poly((X - 6) * (X - 7), X)
        and p.is_irreducible,
        "Unexpected factor structure",
    )
    face = sy.Matrix(C.tolist())
    v = sy.Matrix(opening.tolist())
    x = face.T * v
    dynamic = face * G.inv() * x
    static = v - dynamic
    norm = dynamic.dot(dynamic)
    need((face.T * static).is_zero_matrix and static.dot(dynamic) == 0, "Static split")
    vectors = np.column_stack(
        [np.array(x.tolist(), dtype=object), C[listeners + source_rows, :].T]
    )
    polys = poly_maps(vectors.T, chi, G)
    visible = [chi.exquo(chi.gcd(poly)) for poly in polys]
    need(
        visible[0] == p and visible[1] == p and visible[2] == p,
        "Unexplained archived signal",
    )
    need(sy.lcm(visible[3], visible[4]) == chi, "Blind calibration")
    need(
        all(p.rem(q).is_zero for q in visible[5:]),
        "Sharp excitation outside recorded band",
    )
    mp.mp.dps = 100
    records = []
    for factor, mult in factors:
        for (lo, hi), copies in factor.intervals(eps=sy.Rational(1, 10**70)):
            need(
                0 < lo <= hi < 36 and copies == mult == 1,
                "Degenerate or unstable interval",
            )
            lam = (lo + hi) / 2
            theta = mp.acos(1 - mp.mpf(str(lam.evalf(90))) / 18)
            selected = [q.rem(factor).is_zero for q in visible]
            share = (
                polys[0].eval(lam) / (chi.diff().eval(lam) * lam * norm)
                if selected[0]
                else sy.Integer(0)
            )
            need((0 < share < 1) == selected[0], "Mode weight")
            # Isolating bracket rounded outwards, preserving rational roots exactly.
            num = 10**14
            lower, upper = sy.floor(lo * num) / num, sy.ceiling(hi * num) / num
            need(chi.count_roots(lower, upper) == 1, "Display bracket")
            records.append(
                dict(
                    eigenvalue_interval=[str(lower), str(upper)],
                    radians_per_sample=float(mp.nstr(theta, 14)),
                    period_samples=float(mp.nstr(2 * mp.pi / theta, 14)),
                    multiplicity=1,
                    excited=selected[0],
                    near=selected[1],
                    far=selected[2],
                    isolated=selected[3],
                    connected=selected[4],
                    opening_share=float(share.evalf(14)),
                    source_edges=[
                        i for i, ok in zip(source_rows, selected[5:], strict=True) if ok
                    ],
                    **{"lambda": float(lam.evalf(14))},
                )
            )
    records.sort(key=lambda a: a["lambda"])
    for i, row in enumerate(records, 1):
        row["id"] = i
    need(
        len(records) == G.rows
        and abs(sum(r["opening_share"] for r in records) - 1) < 1e-12,
        "Mode resolution",
    )
    return records, dict(
        gram_characteristic=list(map(str, coefficients(chi))),
        opening_resolvent_numerator=list(map(str, coefficients(polys[0]))),
        dynamic_squared_norm=str(norm),
        static_squared_norm=str(static.dot(static)),
        static_nonzero_seams=int(sum(x != 0 for x in static)),
    )


def sharp_histories(seen, sources, c, old, g):
    rows = [s["edge"] for s in sources]
    Q = -c[rows].T
    active = list(map(int, np.flatnonzero(Q.any(axis=0))))
    need(
        len(active) == 4 and len(sy.Matrix(Q.tolist()).rref()[1]) == 4,
        "Unseparated sharp sources",
    )
    values = np.array(list(seen), dtype=object).T
    starts = Q @ values
    # Identical increments on all seams iff the initial q1 agrees (q0 fixed).
    histories = {}
    for vec, shot in zip(starts.T, seen.values(), strict=True):
        histories.setdefault(tuple(vec), []).append(shot)
    need(len(histories) == 16, "Wrong changing history count")
    # The first 27 receiving increments suffice to distinguish all 16 histories.
    first = np.array(list(histories), dtype=object).T
    prior = first * 0
    distinguish = [set() for _ in old]
    vectors = np.zeros((len(old), len(histories), 27), dtype=object)
    for i in range(27):
        vectors[:, :, i] = c[old] @ first
        prior, first = first, 18 * first - g @ first - 81 * prior
    for j, v in enumerate(vectors):
        distinguish[j].update(tuple(row) for row in v)
    need(all(len(x) == 16 for x in distinguish), "Inseparable recorded sharp histories")
    need(all(len(v) == 4 for v in histories.values()), "Unaccounted opening")
    early = [
        next(t for t in range(1, 28) if len({tuple(row) for row in v[:, :t]}) == 16)
        for v in vectors
    ]
    return dict(
        strict_seams=sources,
        openings=len(seen),
        last_required_shot=max(seen.values()),
        histories=len(histories),
        nonconstant_histories=sum(any(k) for k in histories),
        changing_source_edges=[rows[k] for k in active],
        first_separating_sample_per_listener=early,
        first_shots_for_each_history=list(histories.values()),
    )


def audit(root, ldc):
    run, m, read = field.load(root)
    p, trace, stats = archive(m, read)
    edges, faces, opening, c = field.incidence(m)
    old, new, _, _ = field.listeners(m, edges, c)
    sources = material(root, run, edges, opening)
    seen = witness(m["seed"], sources)
    G, kernel, taps = collider(ldc, edges, faces, c, opening, old, trace, sources, seen)
    modes, algebra = spectral(G, c, opening, p, old + new, [s["edge"] for s in sources])
    classes = sharp_histories(seen, sources, c, old, np.array(G.tolist(), dtype=object))
    owners = sorted({owner for edge in edges for owner in edge})
    D = sy.zeros(len(owners), len(edges))
    for i, (a, b) in enumerate(edges):
        D[owners.index(a), i] = 1
        D[owners.index(b), i] = -1
    need((D * sy.Matrix(c.tolist())).is_zero_matrix, "Unbalanced calibration")
    nullity = len(edges) - len(faces)
    return dict(
        schema="oph.observer-census.free-modes.v1",
        release=run["release"],
        run=run["run"],
        manifest_sha256=field.MANIFEST,
        chart_sha256=run["files"][run["face_field_manifest"]]["sha256"],
        trace_sha256=m["files"]["ticks.ndjson"]["sha256"],
        material_sha256=run["files"][run["run"] + "/material/rows.u8"]["sha256"],
        electric_kernel_sha256=run["electric_kernel_sha256"],
        collider_electric_field_sha256=kernel,
        seed=m["seed"],
        shot=m["shot"],
        scope=m["scope"],
        address_base=m["key_offset_base"],
        listeners={
            name: list(edges[i])
            for name, i in zip(
                ("near", "far", "isolated", "connected"), old + new, strict=True
            )
        },
        frequencies=len(modes),
        excited=sum(m["excited"] for m in modes),
        static_dimension=nullity,
        fixed_divergence_static_dimension=nullity - len(D.rref()[1]),
        modes=modes,
        sharp=classes,
        first_increment_panel=taps,
        record_fit=stats,
        exact=algebra,
        calibration_faces=len(faces),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=field.MOUNT)
    parser.add_argument("--collider", type=Path, default=field.COLLIDER)
    parser.add_argument("--verify", action="store_true")
    opt = parser.parse_args()
    result = audit(opt.archive, opt.collider)
    out = HERE / "modes.json"
    data = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if opt.verify:
        need(data == out.read_text(), "Receipt mismatch")
    else:
        out.write_text(data)
    print(
        result["frequencies"],
        "changing frequencies,",
        result["excited"],
        "excited,",
        result["sharp"]["openings"],
        "sharp openings",
    )
