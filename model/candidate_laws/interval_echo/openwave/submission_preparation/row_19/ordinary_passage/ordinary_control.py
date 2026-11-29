"""Calibrate the even-load flight meter by adding a second freely released ordinary double."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.contrast_memory_spherical_v1.sectors import PairSector
from model.candidate_laws.contrast_memory_spherical_v1 import law
from model.executable_model import Carrier, federation
from .flight import layout, TIMES
from .measure import draw

HERE = Path(__file__).resolve().parent


def run():
    rng = np.random.default_rng(19182204)
    car = federation(0)
    k = 8
    edges, start, end = layout(car)
    marked = {tuple(sorted(e)) for e in edges}
    open_car = Carrier(
        "ordinary transport under the two marked contacts",
        car.n,
        [x for x in car.seams if x not in marked],
    )
    source = next(
        v for v in open_car.neighbours[start] if all(v not in e for e in edges)
    )
    missing = (car.degree - open_car.degree).astype(float)
    one = open_car.laplacian() / 2 - sparse.diags(4 * k * missing)
    sec = PairSector(open_car)
    two = sec.hamiltonian(4 * k) - sparse.diags(
        4 * k * (missing[sec.aa] + missing[sec.bb])
    )
    added = float(
        24 * k
        + two[sec.index(start, source), sec.index(start, source)]
        - one[start, start]
    )
    # A changed crossing bond with one endpoint occupied gives k*q² or k*q²+1
    # with equal odds on its stopped ordinary phase meter. Equal endpoints give zero.
    meters = []
    h0, h1 = law.local_term_parts()
    energies, basis = np.linalg.eigh((h0 + k * h1)[:9, :9])
    for v in car.neighbours[source]:
        assert tuple(sorted((v, source))) not in marked
        row = []
        for occupied in (False, True):
            word = law.SRC.index((2 * int(occupied), 2 * int(v == start)))
            p = [
                float(np.sum(abs(basis[word, abs(energies - e) < 1e-10]) ** 2))
                for e in (0, 4 * k, 4 * k + 1)
            ]
            row.append(draw(rng, 2**23, p).tolist())
        meters.append(row)
    private = int(4 * k * (6 - car.degree[source]))
    assert added == 24 * k + car.degree[source] / 2 - (8 * k + 1)
    cohort = 2**26
    sets = {"launch": np.array([start]), "far_port": np.array([end])}
    sets.update(
        {f"owner_{j}": np.arange(12 * j, 12 * j + 12) for j in range(car.cells)}
    )
    panels = {}
    for name, h, ids in (
        ("probe", one, [start]),
        ("source", one, [source]),
        ("both", two, [sec.index(start, source)]),
    ):
        v = np.zeros(h.shape[0], complex)
        v[ids] = 1
        previous = 0
        frames = []
        for t in TIMES:
            if t > previous:
                v = expm_multiply((-1j * (t - previous)) * h, v)
            previous = t
            weights = abs(v) ** 2
            assert abs(weights.sum() - 1) < 2e-10
            # The complete sharp occupancy configuration is measured in every run.
            counts = draw(rng, cohort, weights / weights.sum())
            frame = {}
            for region, nodes in sets.items():
                labels = (
                    np.isin(sec.aa, nodes).astype(int)
                    + np.isin(sec.bb, nodes).astype(int)
                    if name == "both"
                    else np.isin(np.arange(car.n), nodes).astype(int)
                )
                frame[region] = [int(counts[labels == j].sum()) for j in (0, 1, 2)]
            frames.append(frame)
        panels[name] = frames
    return dict(
        starts=cohort,
        launch=start,
        ordinary_source=source,
        far_port=end,
        times=list(TIMES),
        ordinary_energy=dict(
            added_private_reference_energy=private,
            phase_bins=[0, 4 * k, 4 * k + 1],
            old_and_new_contact_banks=meters,
            exact_added_energy=added,
        ),
        panels=panels,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    arg = cli.parse_args()
    d = run()
    p = HERE / "ordinary.json"
    if arg.write:
        p.write_text(json.dumps(d, separators=(",", ":")) + "\n")
    else:
        assert json.loads(p.read_bytes()) == d
    print(
        "Added ordinary energy",
        d["ordinary_energy"]["exact_added_energy"],
        "at",
        d["ordinary_source"],
    )
