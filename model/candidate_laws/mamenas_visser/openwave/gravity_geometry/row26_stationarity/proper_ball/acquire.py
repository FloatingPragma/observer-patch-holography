"""Acquire native sign, sector, clock and independent material spectrum records."""

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import ConvexHull

from material import (
    arms,
    basis,
    compress,
    distribution,
    geometry,
    group,
    lengths,
    setting,
)

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[6]))
from model.candidate_laws.mamenas_visser import candidate as law  # noqa: E402

DESIGN = "1ffd83b4fb60c7132a4062263e5f3851e758061babc4837579aee20c83bf1a0a"
EDGES = sorted(law.LABELLING)
GATEWAYS = (0, 8, 10)
EXPOSED = [edge for edge in EDGES if set(edge).intersection(GATEWAYS)]
VISIBLE = sorted({i for e in EXPOSED for i in e})
FEATURES = [basis(u, EDGES, VISIBLE) for u in range(4096)]
LABEL = np.array([compress(u, VISIBLE) for u in range(4096)])
SECTOR = 2**43
OFFERS = 2**48
ACTIVE = (1, 3, 5)


def check_sources():
    assert hashlib.sha256((HERE / "DESIGN.md").read_bytes()).hexdigest() == DESIGN
    topology = json.loads(
        (HERE.parent / "boundary_transmission/transmissions.json").read_bytes()
    )
    routes = json.loads((HERE.parent / "regional_capacity/capacity.json").read_bytes())[
        "routes"
    ]["paths"]
    assert (
        topology["cell"] == 2 and tuple(p[0] for p in routes if len(p) == 1) == GATEWAYS
    )
    assert VISIBLE == [i for i in range(12) if i != 4]
    assert [sum(group(e) == i for e in EDGES) for i in range(3)] == [5, 5, 20]
    return topology["gates_sha256"]


def native_banks():
    stocks = [p / 3 for p in law.SECTORS]
    gates = {}
    max_error = 0
    for edge in EDGES:
        gamma, delta = law.cell_seam_terms(edge)
        contrast = math.sqrt(2)
        h = 1j * contrast * gamma + contrast**2 * delta
        spectra = []
        for z, rho in enumerate(stocks):
            for amplitude in (0, 0.5, contrast):
                for k, op in enumerate(law.seam_kraus(edge, amplitude)):
                    max_error = max(
                        max_error,
                        np.max(np.abs(op @ rho @ op.conj().T - (rho if k == z else 0))),
                    )
            block = h[3 * z : 3 * z + 3, 3 * z : 3 * z + 3]
            values = np.linalg.eigvalsh(block)
            assert np.allclose(values, [-values[2], 0.0, values[2]], atol=1e-12)
            spectra.append(values.tolist())
        gates[edge] = spectra
    probs = {}
    for same in (False, True):
        left, right = stocks[0], stocks[0 if same else 1]
        swap = [
            (1 - law.probability(u, v)) / 2
            for u, v in ((left, left), (right, right), (left, right))
        ]
        probs[same] = [
            math.prod(q if word & mask else 1 - q for mask, q in zip((4, 2, 1), swap))
            for word in range(8)
        ]
        assert math.isclose(
            sum(probs[same][i] for i in ACTIVE), 8 / 27 if same else 4 / 9
        )
    return gates, probs, float(max_error)


def group_receipts(rng, coeff, p, word_rates, spectra):
    word_count = rng.multinomial(SECTOR, np.bincount(LABEL, weights=p, minlength=2048))
    rows = []
    all_u = np.arange(4096)
    for edge in EDGES:
        i, j = edge
        pair_outcome = 2 * ((all_u >> i) & 1) + ((all_u >> j) & 1)
        pair_p = np.bincount(pair_outcome, weights=p, minlength=4)
        retained = rng.multinomial(OFFERS, pair_p)
        # Separate stocks supply complete sign tuples and a fair hand at
        # each native agreement class. Their costs are explicit in the receipt.
        sign = [rng.multinomial(OFFERS, word_rates[c]).tolist() for c in (False, True)]
        ticks = [int(rng.binomial(OFFERS, 0.5)) for c in (False, True)]
        # Different cohort: each port-enrolled retained pair triggers an actual
        # activation, then an independent projective measurement of H on its left
        # triplet. A/B eigenline counts are distinct; a quiet offer returns H=0.
        spec = []
        for tag, n in enumerate(retained):
            q = sum(word_rates[tag in (0, 3)][k] for k in ACTIVE)
            spec.append(rng.multinomial(n, [1 - q, q / 3, q / 3, q / 3]).tolist())
        rows.append(
            dict(pair=retained.tolist(), signs=sign, ticks=ticks, spectrum=spec)
        )
    return word_count.tolist(), rows


def mesh(length):
    # Use the native coordinate frame to fix all named edges, then rebuild
    # from lengths. Qhull independently measures each convex body.
    native = np.asarray(law.port_vectors()[0], float)
    axis = native[0] / np.linalg.norm(native[0])
    assert np.isclose(native[3] @ axis / np.linalg.norm(native[3]), -1)
    u, v, m = length
    r = m / (2 * math.sin(math.pi / 5))
    h = math.sqrt(m * m - (2 * r * math.sin(math.pi / 10)) ** 2) / 2
    pts = []
    for i, vector in enumerate(native):
        if i in (0, 3):
            dist = u if i == 0 else v
            pts.append((1 if i == 0 else -1) * (h + math.sqrt(dist**2 - r * r)) * axis)
        else:
            radial = vector - axis * (vector @ axis)
            north = tuple(sorted((0, i))) in EDGES
            pts.append(
                r * radial / np.linalg.norm(radial) + (1 if north else -1) * h * axis
            )
    coords = np.array(pts)
    error = max(
        abs(np.linalg.norm(coords[i] - coords[j]) - length[group((i, j))])
        for i, j in EDGES
    )
    hull = ConvexHull(coords)
    pairs = {
        tuple(sorted((int(i), int(j))))
        for f in hull.simplices
        for i, j in zip(f, np.roll(f, -1))
    }
    assert pairs == set(EDGES) and error < 1e-12
    assert np.allclose([hull.area, hull.volume], geometry(*length), atol=2e-12, rtol=0)
    return [hull.area, hull.volume], float(error)


def collect():
    gh = check_sources()
    gates, probs, error = native_banks()
    rng = np.random.default_rng(261129)
    panels = []
    for name, t in arms():
        coeff = setting(name, t)
        p = np.array(distribution(coeff, FEATURES))
        assert np.min(p) > 0 and np.isclose(sum(p), 1)
        words, rows = group_receipts(rng, coeff, p, probs, gates)
        body, mesh_error = mesh(lengths(*coeff[:3]))
        panels.append(
            dict(
                arm=name,
                t=t,
                setting=coeff,
                joint_sector=words,
                edges=rows,
                mesh=body,
                measured_edge_error=mesh_error,
            )
        )
    return dict(
        design=DESIGN,
        formation_gates_sha256=gh,
        seed=261129,
        sector_trials=SECTOR,
        offers=OFFERS,
        native_source_sha256=hashlib.sha256(
            Path(law.__file__).read_bytes()
        ).hexdigest(),
        cell=2,
        gateways=GATEWAYS,
        edges=EDGES,
        exposed=EXPOSED,
        visible=VISIBLE,
        active_indices=ACTIVE,
        support_angles=np.array(law.port_vectors()[0], float).tolist(),
        branch_matrix_max_error=error,
        spectra=[gates[e] for e in EDGES],
        panels=panels,
    )


def compare_or_write(path, obj, write):
    data = json.dumps(obj, separators=(",", ":"), allow_nan=False).encode() + b"\n"
    if write:
        path.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    result = collect()
    compare_or_write(HERE / "material.json.gz", result, cli.parse_args().write)
    print(
        len(result["panels"]),
        "independent source/shape panels;",
        len(EXPOSED),
        "exposed native seams",
    )
