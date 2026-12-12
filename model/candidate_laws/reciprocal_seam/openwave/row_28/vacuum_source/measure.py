"""Check the closed comparison and its proposed three local directions."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp

from model.experiments.joined_seam.current_epoch import oriented_cell_frames

from model.candidate_laws.reciprocal_seam.openwave.row_28.carrier_ruler import (
    measure as survey,
)

HERE = Path(__file__).resolve().parent
STATIONS = HERE.parent / "normal_transport/stations.json"
CUT = "level202-r7904"


def sphere(rows):
    _, cycles = survey.polygons(rows)
    assert sum(cycles) == 3 * len(rows)
    # In units of pi, 2 V - F is the total angle excess for a smooth triangulation.
    return 2 * len(cycles) - len(rows)


def census():
    chart = json.loads((survey.HERE / "charts.json").read_text())
    comparisons = {}
    for level, packed in chart["complete"].items():
        rows = survey.decode_chart(packed, level)
        survey.read_complete(rows)
        original = sphere(rows)
        # Reverse one rotation. The graph stays fixed and its surface changes.
        changed = sphere({**rows, 0: list(reversed(rows[0]))})
        assert original == 4 and changed == 0
        comparisons[level] = dict(
            triangles=len(rows), excess_pi=original, reversed_one_pi=changed
        )
    return comparisons


def directions():
    tables = json.loads((STATIONS.parent / "readings.json").read_bytes())
    raw = STATIONS.read_bytes()
    assert sha256(raw).hexdigest() == tables["station_sha256"]
    assert tables["manifest_sha256"] == survey.MANIFESTS[CUT]
    rows = json.loads(raw)
    home = next(r for r in rows if r["owner"] == survey.RECEIVER)
    triples = sorted({tuple(sorted(row["ports"])) for row in rows})
    assert len(triples) == 2
    frame = oriented_cell_frames()[0]
    proj = sp.eye(3) - sp.ones(3) / 3

    def projected(ports):
        gram = frame[:, list(ports)] * proj
        return (gram.T * gram).applyfunc(sp.simplify)

    for ports in triples:
        g = projected(ports)
        assert g[0, 0] > 0
        assert (g / g[0, 0]).applyfunc(sp.simplify) == 3 * proj / 2
    assert (
        projected([0, 3, 4]).rank() < 2
        or (projected([0, 3, 4]) / projected([0, 3, 4])[0, 0]).applyfunc(sp.simplify)
        != 3 * proj / 2
    )
    return dict(
        station_sha256=tables["station_sha256"],
        stations=len(rows),
        centre=home["owner"],
        centre_ports=home["ports"],
        triples=[list(t) for t in triples],
        projected_cosine="-1/2",
    )


def controls():
    # Local orthonormal curvature components R_{0303}, R_{1313}, R_{2323}.
    # Radius one in every comparison, so area is 4 pi and intrinsic K is one.
    # Shape entries in this panel are determinants. Matter includes coupling.
    panel = {}

    def read(name, z, p, q, spatial, temporal, matter, expected):
        delta = spatial - temporal
        beam = z + F(p + q, 2)
        result = 3 - 3 * delta + 2 * beam - matter
        assert result == expected
        panel[name] = dict(
            shape=str(delta),
            normal_beam=str(beam),
            stress=str(matter),
            inferred_lambda=str(result),
        )

    read("flat", 0, 0, 0, 1, 0, 0, 0)
    read("unit_positive_curvature", -1, 1, 1, 0, 0, 0, 3)
    read("product_of_two_unit_curvature_spaces", -1, 0, 0, 0, 0, 0, 1)
    # Spherical static vacuum with M=1/8 and K=1/4.
    read("tidal_vacuum", -F(1, 2), F(1, 8), F(1, 8), F(1, 2), 0, 0, F(3, 4))
    # Flat FLRW, kappa*rho=1, pressure=0, Lambda=2, H^2=1, H'= -1/2.
    read("dust", -F(1, 2), 1, 1, 1, 1, 2, 2)
    return panel


def run(archive=None):
    comparisons = census()
    hashes = {k: survey.MANIFESTS[k] for k in [*comparisons, CUT]}
    if archive:
        for key, digest in hashes.items():
            manifest = (archive / key / "manifest.json").read_bytes()
            assert sha256(manifest).hexdigest() == digest
            meta = json.loads(manifest)
            assert meta["release"] == survey.RELEASE
            if key in comparisons:
                assert (
                    meta["files"][key + "/material/neighbors.u32"]["sha256"]
                    == survey.NEIGHBORS[key]
                )
    return dict(
        release=survey.RELEASE,
        manifests=hashes,
        archived_charts=comparisons,
        frame_calibration=directions(),
        constructed_controls=controls(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", type=Path)
    print(json.dumps(run(parser.parse_args().archive), indent=2))
