"""Exact readout completeness on the registered radius-3,000 face aperture."""

import argparse
from collections import Counter
from contextlib import closing
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sqlite3
import subprocess
import sys

import numpy as np
import sympy as sy

from panel import instant_panel

HERE = Path(__file__).resolve().parent
COLLIDER = HERE.parents[6] / "large-defect-collider"
RELEASE = "20261203-electric-seams-v1"
RUN = "level202-r3000"
MOUNT = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations"
)
MANIFEST = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
N = 52


def check(ok, label):
    if not ok:
        raise ValueError(label)


def load(archive):
    root = archive / RUN
    data = (root / "manifest.json").read_bytes()
    run = json.loads(data)
    check(
        sha256(data).hexdigest() == MANIFEST
        and (run["run"], run["release"]) == (RUN, RELEASE),
        "Run identity",
    )

    def checked(name):
        data = (root / "face-field" / name).read_bytes()
        item = run["files"][RUN + "/face-field/" + name]
        check(
            len(data) == item["bytes"] and sha256(data).hexdigest() == item["sha256"],
            name,
        )
        return data

    m = json.loads(checked("manifest.json"))
    check(
        m["initial_face_field"] == 0
        and m["field_step"] == "1/3"
        and m["denominator"] == "9^tick"
        and m["ticks"] == 3000,
        "Wrong field experiment",
    )
    check(m["seed"] == run["seed"] and m["shot"] == 0, "Wrong preparation")
    return run, m, checked


def incidence(m):
    edges = [
        (int(a), int(b)) for a, b, _ in m["chart_edges_and_initial_outward_thirds"]
    ]
    faces = [list(map(int, f)) for f in m["declared_faces_by_offset"]]
    opening = np.array(
        [v for _, _, v in m["chart_edges_and_initial_outward_thirds"]], dtype=object
    )
    check(
        len(set(edges)) == len(edges) == 193 and all(a < b for a, b in edges),
        "Seam names",
    )
    check(
        len(faces) == 27 and all(len(set(f)) == len(f) == 6 for f in faces), "Face list"
    )
    c = np.zeros((len(edges), len(faces)), dtype=object)
    for j, f in enumerate(faces):
        for a, b in zip(f, f[1:] + f[:1]):
            c[edges.index(tuple(sorted((a, b)))), j] = 1 if a < b else -1
    return edges, faces, opening, c


def listeners(m, edges, c):
    archive = [edges.index(tuple(map(int, r))) for r in m["receivers_by_offset"]]
    z = np.zeros((2, c.shape[1]), dtype=object)
    z[0, 2] = 1
    z[1, [3, 5, 8, 13]] = [1, -1, -1, 1]
    patterns = z @ c.T
    added = [int(np.flatnonzero(x)[0]) for x in patterns]
    return archive, added, z, patterns


def replay(collider, edges, faces, opening, patterns):
    tests = {
        "parked": np.zeros_like(opening),
        "frozen": np.zeros_like(opening),
        "blank": -opening,
    }
    for i, p in enumerate(patterns):
        tests[f"plus{i}"] = p
        tests[f"minus{i}"] = -p
    obj = dict(
        collider=str(collider),
        edges=edges,
        faces=faces,
        opening=opening.tolist(),
        steps=N,
        tests={k: v.tolist() for k, v in tests.items()},
    )
    data = subprocess.check_output(
        ["node", str(HERE / "replay.mjs")], input=json.dumps(obj).encode()
    )
    obj = json.loads(data)
    return obj["sha256"], {
        k: np.array([[int(x) for x in row] for row in v], dtype=object)
        for k, v in obj["readings"].items()
    }


def rank_test(c, old, new, z, opening, observed):
    """Map (q1,q0) to the signed difference histories at chosen seams."""
    f = c.shape[1]
    gram = c.T @ c
    check(sy.Matrix(gram.tolist()).det() != 0, "Dependent faces")
    check(
        np.array_equal(z @ gram, z * np.array([[6], [7]], dtype=object)),
        "Wrong eigenvalue",
    )
    check(
        not (c[old] @ z.T).any() and not (z @ (c.T @ opening)).any(),
        "Hidden pattern visible or present",
    )
    check(
        (np.count_nonzero(c @ z.T, axis=1) <= 1).all(),
        "Old pairs might need only one more listener",
    )
    a = 18 * np.identity(f, dtype=object) - gram
    q = np.identity(2 * f, dtype=object)
    prev, now = q[f:], q[:f]
    blocks = []
    for _ in range(N):
        blocks.append(c[old + new] @ now)
        prev, now = now, a @ now - 81 * prev
    obs = np.stack(blocks)

    def matrix(t, ix, cols):
        return sy.Matrix(obs[:t, ix, :cols].reshape(-1, cols).tolist())

    def rank(m):
        return len(m.rref()[1])

    # Small integer rows. Exact reduction gives a rank certificate and a left inverse.
    report = {}
    for name, t, k in [
        ("known_zero_initial_magnetic", 26, f),
        ("free_initial_pair", 52, 2 * f),
    ]:
        old_rank = rank(matrix(t, [0, 1], k))
        replacement = matrix(t, [2, 3], k)
        pivots = list(replacement.T.rref()[1])
        previous = rank(matrix(t - 1, [2, 3], k))
        check(
            len(pivots) == k and previous == k - 1 and old_rank == k - (k // f) * 2,
            "Unexpected detector rank",
        )
        delta = (observed[1 : t + 1, new] - 9 * observed[:t, new]).reshape(-1)
        solve = replacement[pivots, :].inv() * sy.Matrix(delta[pivots].tolist())
        q1 = -(c.T @ opening)
        check(
            list(solve) == list(q1) + [0] * (k - f),
            "Failed reconstruction from the new detectors",
        )
        report[name] = dict(
            dimensions=k,
            original_rank=old_rank,
            replacement_rank=len(pivots),
            samples=t,
            one_fewer_rank=previous,
            recovered_q1=list(map(int, solve[:f])),
            recovered_q0=list(map(int, solve[f:])),
        )
    # Keep both dynamic taps and find the 27 other opening readings recoverable by inversion.
    spare = [i for i in range(len(c)) if i not in new]
    skip = [spare[i] for i in sy.Matrix(c[spare].T.tolist()).rref()[1]]
    kept = [i for i in range(len(c)) if i not in skip]
    check(len(skip) == f and all(i in kept for i in new), "No static completion")
    rhs = (
        -np.array(report["free_initial_pair"]["recovered_q1"], dtype=object)
        - c[kept].T @ observed[0, kept]
    )
    omitted = sy.Matrix(c[skip].T.tolist()).inv() * sy.Matrix(rhs.tolist())
    check(
        list(omitted) == list(opening[skip]),
        "Missing static readings did not reconstruct",
    )
    report["arbitrary_opening_electric"] = {
        "fixed_taps_with_replacements": len(kept),
        "omitted_chart_edge_indices": skip,
    }
    return report


def verify_archive(m, checked, c, opening, old, observed):
    ticks = checked("ticks.ndjson")
    offsets = np.frombuffer(checked("offsets.u64"), dtype="<u8")
    check(
        len(offsets) == m["ticks"] + 2
        and offsets[0] == 0
        and offsets[-1] == len(ticks),
        "Trace bounds",
    )
    # Sparse integer face recurrence, independent of the Collider's rational two-kick code.
    gram = c.T @ c
    a = 18 * np.identity(len(gram), dtype=object) - gram
    rows = [[(int(j), int(row[j])) for j in np.flatnonzero(row)] for row in a]
    x = opening[old].copy()
    last = [0] * len(a)
    now = list(-(c.T @ opening))
    dynamic = np.zeros(len(c), dtype=bool)
    for t in range(m["ticks"] + 1):
        line = json.loads(ticks[int(offsets[t]) : int(offsets[t + 1])])
        outward = [int(v, 16) for v in line["outward_numerators_hex"]]
        peer = [-int(v, 16) for v in line["peer_numerators_hex"]]
        if t:
            if t <= N:
                step = c @ np.array(now, dtype=object)
                check(
                    np.array_equal(step, observed[t] - 9 * observed[t - 1]),
                    "Collider vs recurrence",
                )
                dynamic |= step != 0
                check(list(observed[t, old]) == outward, "Collider vs archive")
            x = 9 * x + c[old] @ np.array(now, dtype=object)
            last, now = (
                now,
                [
                    sum(now[j] * v for j, v in row) - 81 * u
                    for row, u in zip(rows, last)
                ],
            )
        check(
            t == line["tick"] and list(x) == outward == peer,
            f"Archive disagreement at {t}",
        )
    check(
        np.array_equal(
            dynamic, np.any(c[:, [i for i in range(c.shape[1]) if i != 2]] != 0, axis=1)
        ),
        "Unresolved chart edge",
    )
    check(
        not np.any(gram[2, :2]) and not np.any(gram[2, 3:]) and (c.T @ opening)[2] == 0,
        "Supposedly silent component can move",
    )
    return dynamic


def cross_match(archive, collider, edges, opening):
    """Only after measuring, query both endpoint memberships, including additional stations."""
    sys.path.insert(0, str(collider / "science/electric_catalogue"))
    from profiles import source, checked_bytes, CATALOGUES

    folder, cat = source(archive, RUN)

    def fetch(ref, sql, args=()):
        packed = checked_bytes(
            (folder / ref["file"]).read_bytes(), ref["compressed_sha256"], ref["file"]
        )
        raw = checked_bytes(gzip.decompress(packed), ref["sha256"], ref["file"])
        with closing(sqlite3.connect(":memory:")) as db:
            db.deserialize(raw)
            return list(db.execute(sql, args))

    owners = sorted({x for e in edges for x in e})
    marks = ",".join(["?"] * len(owners))
    supplemental = fetch(
        cat["unmapped"],
        f"SELECT station_offset FROM unlinked_formed_halves WHERE station_offset IN ({marks})",
        owners,
    )
    check(not supplemental, "A chart owner is outside complete coverage")
    routes = fetch(
        cat["routes"]["l202"],
        f"SELECT station,component_id FROM stations WHERE station IN ({marks})",
        owners,
    )
    components = sorted({k for _, k in routes})
    formed = {}
    mapped = {}
    for part in cat["parts"]:
        ids = [i for i in components if part["first"] <= i <= part["last"]]
        if not ids:
            continue
        sql = (
            "SELECT component_id,first_offset,second_offset,first_primary_flux_thirds,second_primary_flux_thirds FROM seams WHERE component_id IN ("
            + ",".join(["?"] * len(ids))
            + ")"
        )
        for cid, a, b, u, v in fetch(part, sql, ids):
            check(
                a not in formed and b not in formed and u == -v, "Overlapping endpoints"
            )
            formed[a] = formed[b] = cid
            if (a, b) in edges:
                i = edges.index((a, b))
                check(opening[i] == u, "Electric seam and catalogue disagree")
                mapped[i] = cid
    check(
        all(i in mapped for i in np.flatnonzero(opening)), "Unmatched opening transfer"
    )
    return dict(sorted(mapped.items())), formed, {k for k, _ in routes}, CATALOGUES[RUN]


def increments(x):
    return x[1:] - 9 * x[:-1]


def controls(edges, c, old, new, patterns, records):
    check(
        not records["blank"].any() and not increments(records["frozen"]).any(),
        "Blank or frozen signal",
    )
    checks = []
    for i, mask in enumerate(patterns):
        net = Counter()
        for (a, b), v in zip(edges, mask):
            net[a] += v
            net[b] -= v
        check(not any(net.values()), "Control injected charge")
        pulse = records[f"plus{i}"] - records["parked"]
        negative = records[f"minus{i}"] - records["parked"]
        check(
            not (pulse + negative).any() and not pulse[:, old].any(),
            "Leak or wrong sign",
        )
        check(not pulse[:, new[1 - i]].any(), "Control visible on other detector")
        d = increments(pulse)
        check(
            np.array_equal(d[0], -c @ (c.T @ mask)) and d[0, new[i]] != 0,
            "Missing signed control",
        )
        checks.append(
            dict(
                mask=i + 1,
                seam=edges[new[i]],
                opening=int(pulse[0, new[i]]),
                plus_increment=str(Fraction(d[0, new[i]], 9)),
                minus_increment=str(Fraction(-d[0, new[i]], 9)),
                zero_net_change_all_owners=True,
                old_direct_contrast_zero_through=N,
                other_replacement_contrast_zero_through=N,
            )
        )
    return checks


def first(values):
    for t, v in enumerate(values, 1):
        if v:
            return dict(sample=t, increment=str(Fraction(int(v), 9**t)))
    return None


def attribution(c, opening, old, observed, matched):
    """Superpose the declared opening values. These are counterfactual contributions."""
    columns = list(map(int, np.flatnonzero(opening)))
    start = np.diag(opening)[:, columns]
    gram = c.T @ c
    q = -c.T @ start
    last = q * 0
    rows = []
    for _ in range(N):
        rows.append(c @ q)
        last, q = q, 18 * q - gram @ q - 81 * last
    traces = np.stack(rows)
    check(
        np.array_equal(traces.sum(axis=2), increments(observed)),
        "Unexplained field increment",
    )
    check(not (c.T @ start[:, 0]).any(), "First source should have no instrument face")
    check(
        len(sy.Matrix(traces[:27, old].reshape(-1, len(columns)).tolist()).rref()[1])
        == 3,
        "Source map rank",
    )
    return [
        dict(
            chart_index=i,
            footprint=matched[i],
            changing_seams_if_alone=int(np.any(traces[:, :, j] != 0, axis=0).sum()),
            first_increment_at_archived_pairs=[first(traces[:, x, j]) for x in old],
        )
        for j, i in enumerate(columns)
    ]


def audit(archive, collider):
    run, m, checked = load(archive)
    edges, faces, opening, c = incidence(m)
    old, new, z, patterns = listeners(m, edges, c)
    digest, records = replay(collider, edges, faces, opening, patterns)
    parked = records["parked"]
    ctl = controls(edges, c, old, new, patterns, records)
    ranks = rank_test(c, old, new, z, opening, parked)
    dynamic = verify_archive(m, checked, c, opening, old, parked)
    delta = increments(parked)
    # For q0=0, each first-27 map is a monic polynomial in 18I-S. The full
    # span stabilizes by the characteristic polynomial of the 27-face step.
    classes = {}
    for i, v in enumerate(delta[:27].T):
        if not dynamic[i]:
            continue
        sign = 1 if next(a for a in v if a) > 0 else -1
        key = tuple(sign * v)
        classes.setdefault(key, []).append((i, sign))
        base, basesign = classes[key][0]
        check(
            np.array_equal(sign * delta[:, i], basesign * delta[:, base]),
            "Held trace group split",
        )
    matched, formed, routed, catalogue = cross_match(archive, collider, edges, opening)
    check(
        all(not set(edges[i]) & routed for i in old + new),
        "Listener is a catalogue participant",
    )
    ids = list(map(int, np.flatnonzero(dynamic)))
    no_endpoint = [i for i in ids if not set(edges[i]) & formed.keys()]
    no_route = [i for i in ids if not set(edges[i]) & routed]
    index = {i: (j, s) for j, v in enumerate(classes.values(), 1) for i, s in v}
    field = []
    for i, (a, b) in enumerate(edges):
        group, sign = index.get(i, (0, 0))
        field.append(
            dict(
                edge=i,
                owners=[a, b],
                opening=opening[i],
                strict_footprint=matched.get(i),
                formed_owners=[x for x in [a, b] if x in formed],
                routed_owners=[x for x in [a, b] if x in routed],
                history_group=group,
                orientation=sign,
                first_change=first(delta[:, i]),
            )
        )
    return dict(
        schema="oph.observer-census.field.v1",
        release=RELEASE,
        run=RUN,
        seed=m["seed"],
        shot=m["shot"],
        manifest_sha256=MANIFEST,
        catalogue_sha256=catalogue,
        chart_sha256=run["files"][run["face_field_manifest"]]["sha256"],
        trace_sha256=m["files"]["ticks.ndjson"]["sha256"],
        collider_electric_field_sha256=digest,
        address_base=m["key_offset_base"],
        units="e/3",
        scope=m["scope"],
        faces=len(faces),
        owners=len({x for e in edges for x in e}),
        monitored_seams=len(edges),
        collider_increments=N,
        archive_opposite_pairs_checked=2 * (m["ticks"] + 1),
        changing_seams=len(ids),
        strict_chart_seams=len(matched),
        changing_non_strict=sum(i not in matched for i in ids),
        changing_no_formed_endpoint=len(no_endpoint),
        changing_no_station_route=len(no_route),
        distinct_nonconstant_increment_histories_up_to_sign=len(classes),
        archive_listeners=[field[i] for i in old],
        replacement_listeners=[field[i] for i in new],
        commissioned_controls=ctl,
        opposite_sign_corruption_rejected=True,
        frozen_and_blank_unchanged=True,
        sensitivity=ranks,
        simultaneous_panel=instant_panel(c, delta),
        source_decomposition=attribution(c, opening, old, parked, matched),
        seams=field,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=MOUNT)
    parser.add_argument("--collider", type=Path, default=COLLIDER)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    receipt = audit(args.archive, args.collider)
    result = json.dumps(receipt, indent=2) + "\n"
    dest = HERE / "readings.json"
    if args.verify:
        check(result == dest.read_text(), "Receipt mismatch")
    else:
        dest.write_text(result)
    print(
        receipt["changing_seams"],
        "changing seams,",
        receipt["distinct_nonconstant_increment_histories_up_to_sign"],
        "histories up to sign,",
        receipt["archive_opposite_pairs_checked"],
        "archived reciprocal records",
    )
