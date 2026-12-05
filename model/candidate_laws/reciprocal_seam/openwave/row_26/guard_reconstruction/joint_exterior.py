"""Run the charged source, closed preparation, motion and signal tests on one booking."""

import argparse
from collections import deque
from fractions import Fraction as Q
from itertools import permutations, product
from math import acos, pi
from pathlib import Path
import json
import subprocess

import sympy as sp

from ....electric import ElectricField
from ...receipts import matches
from ...row_27.optical_transfer.native import DEFAULT_COLLIDER, load_inputs
from ...row_29.finite_pulse import edge, sides
from .reservoir import experiment
from .overlap_field import measure as minimum_field_contrast
from .sphere_transfer import (
    HERE,
    DEFAULT,
    SMALL,
    MANIFESTS,
    booking,
    services,
    small_rows,
    mounted_rows,
    require,
)


def neighbourhood(guard, at, radius):
    paths = {guard: [guard]}
    q = deque([guard])
    while q:
        u = q.popleft()
        if len(paths[u]) > radius:
            continue
        for v in sorted(at(u)):
            if v not in paths:
                paths[v] = paths[u] + [v]
                q.append(v)
    return paths


def peel(support, at):
    inside = set(support)
    steps = []
    while inside:
        outside = set().union(*(at(x).keys() for x in inside)) - inside
        witnesses = {}
        for v in sorted(outside):
            adjacent = at(v).keys() & inside
            if len(adjacent) == 1:
                witnesses.setdefault(next(iter(adjacent)), v)
        if not witnesses:
            break
        steps.append(sorted(witnesses.items()))
        inside -= witnesses.keys()
    return steps, sorted(inside)


def compact_control(interior, at):
    # Scalar one-vacancy check on the alternative all-upper-single material.
    # A power-invariant subspace in ker(outward hopping) has strictly confined
    # evolution, and contains any eigenmode that stays inside for all time.
    _, inside = peel(interior, at)
    if not inside:
        return 0
    external = sorted(set().union(*(at(x).keys() for x in inside)) - set(inside))
    H = sp.Matrix(
        [
            [17 * len(at(x)) if x == y else -int(y in at(x)) for y in inside]
            for x in inside
        ]
    )
    rows = sp.Matrix([[int(y in at(x)) for y in inside] for x in external])
    weight = rows
    for _ in inside:
        basis = rows.nullspace()
        if not basis:
            return 0
        weight = weight * H
        if weight * sp.Matrix.hstack(*basis) == sp.zeros(len(external), len(basis)):
            return len(basis)
        rows = rows.col_join(weight)
    raise ValueError("Stationary-control dimension failed to close")


def optical_setup(info, row, at, paths):
    def face(a, b):
        start = (a, b)
        ring = []
        for _ in range(6):
            ring.append(a)
            peers = row(b)[0]
            a, b = b, peers[(peers.index(a) + 1) % 3]
            if (a, b) == start:
                k = ring.index(min(ring))
                return tuple(ring[k:] + ring[:k])
        raise ValueError("Physical face did not close")

    physical = {face(u, v) for u in paths for v in row(u)[0]}
    faces = {f for f in physical if all(b in at(a) for a, b in sides(f))}
    roles = set(info["roles"])
    donors = set(info["charge_matched_reference"]["positive_charge_owners"])
    adjacency = {f: {face(b, a) for a, b in sides(f)} & faces for f in faces}
    physical_adjacency = {
        f: {face(b, a) for a, b in sides(f)} & physical for f in physical
    }
    missing = {
        f: sorted(edge(a, b) for a, b in sides(f) if b not in at(a)) for f in physical
    }
    valid = []
    for f in sorted(faces):
        launch = [
            (s, d)
            for s in f
            if s not in roles
            for d in at(s)
            if d not in f and d not in roles and (s in donors) != (d in donors)
        ]
        if not launch:
            continue
        for near, side in permutations(sorted(adjacency[f]), 2):
            for far in sorted(
                physical_adjacency[near] - physical_adjacency[f] - {f, side}
            ):
                if len(missing[far]) > 1:
                    continue
                live = [f, near, side, far]
                windows = []
                for target in live[1:]:
                    common = {edge(*e) for g in live if g != target for e in sides(g)}
                    taps = sorted(
                        (a, b)
                        for u, v in sides(target)
                        for a, b in ((u, v), (v, u))
                        if a not in roles and edge(a, b) not in common
                    )
                    windows.append(taps)
                for sender, reserve in launch:
                    chosen = next(
                        (
                            p
                            for p in product(*windows)
                            if len({sender, *(u for u, v in p)}) == 4
                        ),
                        None,
                    )
                    if chosen:
                        cost = (
                            int(info["roles"][2] not in set().union(*live)),
                            len(missing[far]),
                            min(len(paths[x]) for x in f if x in paths),
                        )
                        valid.append((cost, sender, reserve, live, chosen))
    require(valid, "No two-distance exterior face aperture")
    _, sender, reserve, live, lateral = min(valid)
    f = live[0]
    heads = [(sender, v) for v in f if v in at(sender)]
    require(len(heads) == 2, "Missing facing launch heads")
    heads.extend(lateral)
    active_edges = sorted(
        {edge(*e) for g in live for e in sides(g)} | {edge(sender, reserve)}
    )
    k = f.index(sender)
    ring = f[k:] + f[:k]
    return dict(
        newly_booked_optical_seams=missing[live[3]],
        edges=active_edges,
        faces=live,
        heads=heads,
        ring=ring,
        reserve=reserve,
        last=10,
    )


def oscillator(face, head):
    # Isolated autonomous field hand on a matched replica. Initialize one
    # oriented circulation unit and read its electric and magnetic quadratures.
    edges = [edge(*e) for e in sides(face)]
    field = ElectricField(
        edges, {edge(a, b): 1 if a < b else -1 for a, b in sides(face)}, faces=[face]
    )
    records = []
    for t in range(11):
        records.append([Q(field.read(*head)), Q(field._magnetic[face])])
        field.step(Q(1, 3))
    require(
        len({tuple(r) for r in records}) == len(records),
        "Unresolved local oscillator phase",
    )
    theta = acos(1 - len(face) / 18)
    for a, b, c in zip(records, records[1:], records[2:]):
        require(
            all(c[k] + a[k] == (2 - Q(len(face), 9)) * b[k] for k in (0, 1)),
            "Hand recurrence failed",
        )
    return dict(
        angle_per_update=theta,
        turns_per_update=theta / (2 * pi),
        electric_magnetic_quadratures=[[str(x), str(y)] for x, y in records],
    )


def optics(info, row, at, paths, pairs, collider):
    job = optical_setup(info, row, at, paths)
    rows = []
    for base, held in pairs.values():

        def ordered(wave):
            return sorted(
                wave,
                key=lambda k: (
                    k[2],
                    k[1],
                    tuple((u, s) for u, s in k[0] if s not in (0, 4)),
                ),
            )

        for ordinary, switched in zip(ordered(base), ordered(held), strict=True):
            require(
                (ordinary[1:], base[ordinary]) == (switched[1:], held[switched]),
                "Paired pilot prepared on different primary field",
            )
            require(ordinary[0] != switched[0], "Vacancy switch is missing")
            rows.append(
                [
                    dict(
                        stocks=k[0],
                        field=[
                            (u, v, z)
                            for (u, v), z in k[1]
                            if edge(u, v) in job["edges"]
                        ],
                    )
                    for k in (ordinary, switched)
                ]
            )
    native, _, _ = load_inputs()
    job.update(wasm=native["wasm_sha256"], reader=native["reader_sha256"], pairs=rows)
    result = json.loads(
        subprocess.check_output(
            ["node", str(HERE / "joint_optics.mjs"), str(collider)],
            input=json.dumps(job).encode(),
        )
    )
    panels = {
        k: [[Q(x) for x in row] for row in trace]
        for k, trace in result["pulses"].items()
    }
    p = panels["open"]
    observations = []
    for k, arm in enumerate(("left", "right", "far"), 2):
        arrival = next(t for t, slot in enumerate(p) if slot[k])
        second = next(t for t, slot in enumerate(panels["two"]) if slot[k] != p[t][k])
        delayed = next(t for t, slot in enumerate(panels["hold"]) if slot[k])
        returned = next(t for t, slot in enumerate(panels[arm]) if slot[:2] != p[t][:2])
        require(
            second - arrival == 4 and delayed == arrival + 1,
            "Lost two-mark or hold control",
        )
        beacon = job["heads"][k]
        clock = oscillator(job["faces"][k - 1], beacon)
        pairs_of_marks = (second - arrival) / 4
        observations.append(
            dict(
                exterior_head=beacon,
                clock=clock,
                receiver_updates_per_sender_update_between_marks=pairs_of_marks,
                first_mark=arrival,
                second_mark=second,
                deliberate_wait=delayed,
                first_return_sensitive_to_side_booking=returned,
                sender_port_contrast=[
                    str(p[returned][i] - panels[arm][returned][i]) for i in (0, 1)
                ],
            )
        )
    sender = job["ring"][0]
    survey = {
        str(u): dict(
            native_clock_booked=int(row(u)[1][22]) == 1, local_ports=list(row(u)[0])
        )
        for u in {sender, *[h[0] for h in job["heads"][2:]]}
    }
    return dict(
        sender=sender,
        launch_reserve=job["reserve"],
        newly_booked_optical_seams=job["newly_booked_optical_seams"],
        faces=job["faces"],
        sender_ports=job["heads"][:2],
        sender_clock=oscillator(job["faces"][0], job["heads"][0]),
        receivers=observations,
        archived_station_custody=survey,
        matched_branch_pairs=result["paired"],
        distinct_raw_backgrounds=result["distinct_backgrounds"],
        native_wasm_sha256=job["wasm"],
        optical_reader_sha256=job["reader"],
        signed_panels=result["pulses"],
    )


def acquire(archive, collider):
    transfer = json.loads((HERE / "sphere-transfer.json").read_text())
    small = next(
        s
        for s in transfer["small_spheres"]["level2"]["sources"]
        if s["roles"][2] == 304
    )
    out = {}
    for cut in ("level2", 3000, 7904):
        info = small if cut == "level2" else transfer["level202"]
        row = (
            small_rows(archive, cut)[1]
            if cut == "level2"
            else mounted_rows(archive, cut)
        )
        at = services(row)
        roles = info["roles"]
        paths = neighbourhood(roles[2], at, 12)
        material, pairs = experiment(info, at, booking(roles), paths)
        certificate, rest = peel(roles, at)
        require(not rest, "Six-owner compact vacancy still possible")
        possible = compact_control(
            {u for u, path in paths.items() if len(path) <= 7}, at
        )
        measured = optics(info, row, at, paths, pairs, collider)
        report = dict(
            owners=roles,
            material=material,
            minimum_field_contrast=minimum_field_contrast(
                at,
                roles,
                booking,
                neighbourhood,
                complete=cut == "level2",
                donors=info["charge_matched_reference"]["positive_charge_owners"],
            ),
            compact_region_elimination=certificate,
            six_hop_neutral_control_stationary_dimension=possible,
            optics=measured,
        )
        if cut == 7904:
            require(report == out["level202"], "Larger cut gives different receipts")
        else:
            out["level2" if cut == "level2" else "level202"] = report
    return dict(
        release=transfer["release"],
        manifests={"level2": SMALL["level2"], **MANIFESTS},
        **out,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=DEFAULT)
    parser.add_argument("--collider", type=Path, default=DEFAULT_COLLIDER)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = acquire(args.archive, args.collider)
    path = HERE / "joint-exterior.json"
    if args.write:
        path.write_text(json.dumps(data, indent=2) + "\n")
    else:
        require(matches(path, data), "Reacquired records differ")
    for level in ("level2", "level202"):
        panel = data[level]
        print(
            level,
            panel["material"]["release"],
            panel["material"]["sign_only_equal_minus_opposite"],
        )
