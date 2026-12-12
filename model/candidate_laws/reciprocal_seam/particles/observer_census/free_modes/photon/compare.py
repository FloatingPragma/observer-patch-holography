"""Does a remote electric change identify a journal delivery, a strict source or a photon?"""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import lcm
from pathlib import Path
import subprocess
import sys

import numpy as np
import sympy as sy

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parents[1] / "field")]
import detector as field  # noqa: E402
from preparations import digest, material, need, witness  # noqa: E402

SOURCE = 71
KERNEL = "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6"
LONG = (0, 10, 17, 40, 43, 78)


def scaled(x, steps):
    items = [Fraction(v) for v in x]
    den = lcm(*(q.denominator for q in items))
    return dict(
        denominator=str(den), numerators=[str(int(q * den)) for q in items], steps=steps
    )


def read(collider, edges, faces, tests):
    engine = collider / "docs/LSS/electric-field.js"
    need(digest(engine) == KERNEL, "Collider changed")
    data = dict(engine=str(engine.absolute()), edges=edges, faces=faces, cases=tests)
    batch = json.loads(
        subprocess.check_output(
            ["node", HERE / "receiver.mjs"], input=json.dumps(data).encode()
        )
    )
    return {
        name: np.array([[int(v) for v in row] for row in readings], dtype=object)
        for name, readings in batch.items()
    }


def first(inc, j):
    t = np.flatnonzero(inc[:, j])
    return int(t[0]) + 1 if len(t) else None


def series(inc, j):
    return [str(Fraction(int(v), 9**k)) for k, v in enumerate(inc[:6, j], 1)]


def rings(c, origin):
    # A signal can cross at most one common-face contact per comparison.
    steps = {origin: 0}
    adj = (abs(c) @ abs(c.T)) > 0
    frontier = {origin}
    while frontier:
        frontier = {
            int(y) for x in frontier for y in np.flatnonzero(adj[x]) if y not in steps
        }
        steps.update(dict.fromkeys(frontier, max(steps.values()) + 1))
    return steps


def divergence(edges, vector):
    net = {}
    for (x, y), v in zip(edges, vector, strict=True):
        net[x] = net.get(x, 0) + v
        net[y] = net.get(y, 0) - v
    return {k: v for k, v in net.items() if v}


def audit(root, collider):
    run, m, checked = field.load(root)
    edges, faces, opening, c = field.incidence(m)
    old, _, _, _ = field.listeners(m, edges, c)
    sources = material(root, run, edges, opening)
    shots = witness(run["seed"], sources)
    index = next(i for i, s in enumerate(sources) if s["edge"] == SOURCE)
    need(len(shots) == 64 and len(sources) == 6, "Sharp menu")
    pairs = []
    tests = {}
    for word, shot in shots.items():
        x = np.zeros_like(opening)
        for s, v in zip(sources, word, strict=True):
            x[s["edge"]] = v
        tests[str(shot)] = scaled(x, field.N if shot in LONG else 6)
        if word[index]:
            other = list(word)
            other[index] = 0
            pairs.append([shot, shots[tuple(other)]])
    need(len(pairs) == 32 and [0, 43] in pairs and [40, 17] in pairs, "Witness shots")
    v = np.zeros_like(opening)
    v[SOURCE] = -3
    need(
        tests["0"] == scaled(opening, field.N)
        and tests["40"] == scaled(v, field.N)
        and tests["17"] == scaled(v * 0, field.N),
        "Targets",
    )
    # C has independent columns on this particular closed chart.
    C = sy.Matrix(c.tolist())
    q = C * (C.T * C).inv() * C.T * sy.Matrix(v.tolist())
    need(C.T * (q - sy.Matrix(v.tolist())) == sy.zeros(len(faces), 1), "Turn mismatch")
    loop = int(np.flatnonzero(c[SOURCE])[0])
    local = c[:, loop]
    need(
        not divergence(edges, local)
        and not divergence(edges, q)
        and divergence(edges, v),
        "Charge control",
    )
    need(not local[old].any() and all(q[j] != 0 for j in old), "Opening separation")
    for name, mask in [
        ("frozen", v),
        ("reverse", -v),
        ("distributed", q),
        ("local", local),
        ("opposite", -local),
    ]:
        tests[name] = scaled(mask, field.N)
    bank = read(collider, edges, faces, tests)
    field.verify_archive(m, checked, c, opening, old, bank["0"])
    need(not bank["17"].any(), "Blank")
    for k in ("frozen", "10", "78"):
        need(not field.increments(bank[k]).any() and bank[k][0].any(), "Static control")
    need(
        not (bank["reverse"] + bank["40"]).any()
        and not (bank["opposite"] + bank["local"]).any(),
        "Reversal",
    )
    ref = bank["40"] - bank["17"]
    for yes, no in pairs:
        n = field.N + 1 if [yes, no] in ([0, 43], [40, 17]) else 7
        sample = bank[str(yes)][:n] - bank[str(no)][:n]
        need(
            np.array_equal(sample, ref[: len(sample)]),
            "Unmatched opening or propagation",
        )
    inc = field.increments(ref)
    distributed = bank["distributed"]
    need(
        np.array_equal(
            field.increments(distributed),
            int(tests["distributed"]["denominator"]) * inc,
        ),
        "Source ambiguity",
    )
    support = sorted(map(int, np.flatnonzero(inc.any(axis=0))))
    distance = rings(c, SOURCE)
    need(set(support) == set(distance), "Off-component response")
    for j in support:
        need(first(inc, j) >= distance[j], "Early increment")
    # The footprint and receiver index are joined only after testing for signal.
    matched, formed, routed, catalogue = field.cross_match(
        root, collider, edges, opening
    )
    listeners = []
    for name, j in zip(("Near", "Far"), old, strict=True):
        t = first(inc, j)
        local_inc = field.increments(bank["local"])
        need(
            t == distance[j] and t >= 2 and not set(edges[j]).intersection(routed),
            "Unresolved arrival",
        )
        need(
            first(local_inc, j) is not None
            and not set(edges[j]).intersection(faces[loop]),
            "Detector overlaps pulse or lacks sensitivity",
        )
        need(
            first(field.increments(bank["0"]), j) == t
            and first(field.increments(bank["43"]), j) > t,
            "Earlier arrival",
        )
        listeners.append(
            dict(
                label=name,
                owners=edges[j],
                edge=j,
                first_sample=t,
                increment=series(inc, j)[t - 1],
                series=series(inc, j),
                geometry_lower_bound=distance[j],
                first_without_source=first(field.increments(bank["43"]), j),
                first_local_loop_sample=first(local_inc, j),
                local_loop_series=series(local_inc, j),
                distributed_opening=str(q[j]),
            )
        )
    return dict(
        schema="oph.observer-census.photon-comparison.v1",
        release=run["release"],
        run=run["run"],
        manifest_sha256=field.MANIFEST,
        collider_sha256=KERNEL,
        catalogue_sha256=catalogue,
        electric_kernel_sha256=run["electric_kernel_sha256"],
        seed=run["seed"],
        chart_sha256=run["files"][run["face_field_manifest"]]["sha256"],
        trace_sha256=sha256(checked("ticks.ndjson")).hexdigest(),
        source=dict(
            edge=SOURCE,
            owners=edges[SOURCE],
            footprint=matched[SOURCE],
            opening=int(v[SOURCE]),
        ),
        samples=field.N + 1,
        seams=len(edges),
        changing=len(support),
        outside_index=sum(not set(edges[j]).intersection(routed) for j in support),
        unformed=sum(not set(edges[j]).intersection(formed) for j in support),
        contrasts=[[40, 17], [0, 43]],
        all_matched_openings=sorted(pairs),
        common_steps=6,
        listeners=listeners,
        controls=dict(
            no_increment_shots=[17, 10, 78],
            frozen=True,
            reversal=True,
            local_loop=faces[loop],
            distributed=tests["distributed"],
            distributed_increments_matched=inc.size,
            archive_samples_per_listener=m["ticks"] + 1,
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, default=field.MOUNT)
    p.add_argument("--collider", type=Path, default=field.COLLIDER)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    output = audit(args.archive, args.collider)
    path = HERE / "readings.json"
    raw = json.dumps(output, indent=2, sort_keys=True) + "\n"
    if args.write:
        path.write_text(raw)
    else:
        need(raw == path.read_text(), "Receipt mismatch")
    print(output["changing"], output["outside_index"], output["listeners"])
