"""Acquire matched colour-ring field records on the pinned Large Defect Collider."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import sympy as sp

from ....electric import CHARGE_THIRDS
from ...row_04.phase_domain import APERTURE_SHA256, enrolled_hexagons


HERE = Path(__file__).resolve().parent
OPENWAVE = HERE.parents[1]
SEAM = OPENWAVE.parent
ENROLL = OPENWAVE / "row_02/charged_recoil_grating/closed-enrollment.json"
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
ENROLL_SHA = "ceadc65ccf5ecddb10b0c4d74b8270d875116f25f8c075df2a576d2b36b5467e"
COLLIDER = "1fe8ebffd533269d62452c7ec92f0a6fc13eb150"
WASM = "a97684394bbe65fb823c06918fdea557d027bb166f1c154e94cc59d5195fd1a0"
FIELD = "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6"


def bound_json(path, digest):
    raw = path.read_bytes().replace(b"\r\n", b"\n")
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"Different source at {path.name}")
    return json.loads(raw)


def enrollment():
    receipt = bound_json(ENROLL, ENROLL_SHA)
    assert receipt["manifest_sha256"] == MANIFEST
    return receipt["oriented_gates_owner_peer_slots_rank_receipts_flux"]


def ring_addresses():
    """Ten addressable material owners in the orientation of the deposited ring."""
    return tuple(row[0] for row in enrollment()[:10])


def circuit(vertices):
    return list(zip(vertices, vertices[1:] + vertices[:1], strict=True))


def undirected(edges):
    return {tuple(sorted(edge)) for edge in edges}


def preparation():
    manifest = bound_json(SEAM / "runs/level202-r7904/manifest.json", MANIFEST)
    camera = bound_json(OPENWAVE / "row_04/phase-aperture.json", APERTURE_SHA256)
    assert camera["manifest_sha256"] == MANIFEST and camera["run"] == manifest["run"]
    rows = enrollment()
    ring = ring_addresses()
    back = tuple(row[0] for row in rows[10:20])
    assert len(set(ring + back)) == 20
    assert [row[:2] for row in rows[:21]] == [
        list(edge) for edge in circuit(ring) + circuit(back) + [(ring[0], back[0])]
    ]
    gateways = {(a, b): (rank, l, r, flux) for a, b, rank, l, r, flux in camera["gateways"]
                if rank is not None}
    for a, b, s, t, rank, left, right, flux in rows[:21]:
        key = tuple(sorted((a, b)))
        expected = (rank, left, right, flux) if a < b else (rank, right, left, -flux)
        assert gateways[key] == expected and 0 <= s < 3 and 0 <= t < 3 and rank > 0
    neighbours = {a: set() for a, _ in camera["sites"]}
    for a, b in gateways:
        neighbours[a].add(b)
        neighbours[b].add(a)
    faces = enrolled_hexagons(neighbours)
    # First enrolled hexagon sharing a rim seam with a second, external launch hexagon.
    ring_edges = undirected(circuit(ring))
    receive, launch = next(
        (f, g) for f in faces if ring_edges & undirected(circuit(f))
        for g in faces if set(g).isdisjoint(ring + back)
        and undirected(circuit(f)) & undirected(circuit(g))
    )
    edges = sorted(undirected(circuit(receive) + circuit(launch) + circuit(ring)
                             + circuit(back) + [(ring[0], back[0])]))
    sites = sorted(set(a for edge in edges for a in edge))
    stocks = dict.fromkeys(sites, 4)
    stocks.update(dict.fromkeys(ring, 1))
    stocks.update(dict.fromkeys(back[:3], 5))
    stocks.update(dict.fromkeys(back[3:5], 1))
    stocks[launch[0]] = 5
    charge = sp.Matrix([CHARGE_THIRDS[stocks[a]] for a in sites])
    assert sum(charge) == 0
    incidence = sp.zeros(len(sites), len(edges))
    for j, (a, b) in enumerate(edges):
        incidence[sites.index(a), j], incidence[sites.index(b), j] = 1, -1
    d = incidence[:-1, :]
    flux = d.T * (d * d.T).inv() * charge[:-1, :]
    assert incidence * flux == charge
    heads = [
        next(edge for edge in circuit(ring) if tuple(sorted(edge)) in undirected(circuit(receive))),
        next(edge for edge in circuit(receive) if tuple(sorted(edge)) in undirected(circuit(launch))),
        next(edge for edge in circuit(launch) if tuple(sorted(edge)) not in undirected(circuit(receive))),
    ]
    return {
        "release": manifest["release"], "run": manifest["run"], "manifest_sha256": MANIFEST,
        "enrollment_sha256": ENROLL_SHA, "aperture_sha256": APERTURE_SHA256,
        "collider_commit": COLLIDER, "wasm_sha256": WASM, "reader_sha256": FIELD,
        "ring": list(ring), "compensator_ring": list(back), "faces_receiver_launch": [list(receive), list(launch)],
        "edges": [list(e) for e in edges], "head_pairs_receive_shared_launch": [list(e) for e in heads],
        "stocks_before_colour_assignment": [[a, stocks[a]] for a in sites],
        "initial_outward_thirds": [str(v) for v in flux],
    }


def expected_pilot(job, sign, first, shutter):
    """Independent incidence-matrix face step and divergence check on sharp copies."""
    edges = list(map(tuple, job["edges"]))
    receive, launch = job["faces_receiver_launch"]
    faces = [launch] if shutter else [receive, launch]
    C = sp.zeros(len(edges), len(faces))
    for i, face in enumerate(faces):
        for a, b in circuit(face):
            C[edges.index(tuple(sorted((a, b)))), i] = 1 if a < b else -1
    field = sp.Matrix(job["initial_outward_thirds"])
    initial = field.copy()
    magnetic = sp.zeros(len(faces), 1)
    records, absolute = [], []
    for t in range(5):
        if t == first:
            field += 3 * sign * C[:, -1]
        absolute.append([str(value) for value in field])
        records.append([
            str((field - initial)[edges.index(tuple(sorted((a, b))))] * (1 if a < b else -1))
            for a, b in job["head_pairs_receive_shared_launch"]
        ])
        magnetic -= C.T * field / 3
        field += C * magnetic / 3
    raw = json.dumps(absolute, separators=(",", ":")).encode()
    return records, sha256(raw).hexdigest()


PANELS = {"sham": (0, 0, False), "mark": (1, 0, False), "reverse": (-1, 0, False),
          "delay": (1, 1, False), "shutter": (1, 0, True)}


def acquire(collider):
    job = preparation()
    p = subprocess.run(["node", str(HERE / "native.mjs"), "--collider", str(collider)],
                       input=json.dumps(job), capture_output=True, text=True)
    if p.returncode:
        raise RuntimeError(p.stderr)
    result = json.loads(p.stdout)
    assert result["colour_words"] == 90
    for name, spec in PANELS.items():
        heads, fingerprint = expected_pilot(job, *spec)
        assert result["pilots"][name] == heads
        assert result["absolute_endpoint_traces_sha256"][name] == fingerprint
    assert Fraction(result["pilots"]["mark"][1][0]) != 0
    assert all(row[0] == "0" for row in result["pilots"]["shutter"])
    return {**job, **result}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", required=True, type=Path)
    choose = parser.add_mutually_exclusive_group()
    choose.add_argument("--write", action="store_true")
    choose.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = acquire(args.collider)
    path = HERE / "native.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    elif result != json.loads(path.read_text(encoding="utf-8")):
        raise ValueError("Collider replay differs from saved native.json")
    print("Verified 90 colour words, signed local columns and five reciprocal pilot panels.")


if __name__ == "__main__":
    main()
