"""Optional independent numerical check using Collider's pair-field routines."""

from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix

from . import read as r


def check(folder):
    spec = spec_from_file_location(
        "ldc_coupling", folder / "science/pair_coupling/coupling.py"
    )
    ldc = module_from_spec(spec)
    # The script imports a standalone model.py under the same name as RER.
    package = sys.modules.pop("model")
    prior = sys.path.copy()
    try:
        spec.loader.exec_module(ldc)
    finally:
        sys.modules["model"] = package
        sys.path[:] = prior
    data = json.loads(r.OUT.read_bytes())
    for idx, graph in enumerate(r.setup()[:2]):
        # Collider removes the first (null) mode of a closed chart. Adjoin
        # exactly one uncoupled coordinate to this open aperture to supply it.
        c = np.array(graph.c, dtype=float)
        d = np.array(graph.d, dtype=float)
        cols = np.column_stack([np.zeros(len(c)), c])
        chart = ldc.ch.Chart(
            V=d.shape[0],
            S=d.shape[1],
            F=cols.shape[1],
            owner_index=np.arange(d.shape[0]),
            C=csr_matrix(cols),
            G=csr_matrix(d.T),
            area=np.ones(cols.shape[1]),
            bridge=~np.any(c, axis=1),
        )
        field = ldc.md.Field(chart)
        P, _, err = field.coulomb(np.eye(chart.S))
        assert err < 1e-12
        assert (
            np.max(abs(P - field.Gm @ field.green_columns(np.arange(chart.V)) @ d))
            < 1e-12
        )
        # Check the coupling routine itself using its unit (three-thirds) normalization.
        trials = [
            dict(seam=i, displacement=3, owners=list(edge))
            for i, edge in enumerate(graph.edges)
        ]
        report = ldc.pair_reading(field, chart, trials, {})
        assert (
            report["identity_abs_max"] < 1e-12
            and report["link_phase_kappa_first_record"]["abs_deviation_max"] < 1e-12
        )

        def vector(path):
            return np.array(
                graph.vector(list(map(graph.sites.index, path))), float
            ).ravel()

        for rows in data["reciprocal"][2 * idx : 2 * idx + 2]:
            for arm in rows:
                a, b = arm["writes"]
                predicted = (a * P @ vector(arm["launch"])) @ (
                    b * P @ vector(arm["receiver"])
                )
                assert abs(predicted - float(r.R(arm["J"]))) < 1e-12
        if idx == 0:
            for title in ("booked", "before", "common_turn"):
                rows = data[title]["readings"]
                probes = np.column_stack([vector(t["path"]) for t in rows])
                g = P @ probes @ data["coefficients"]
                expected = np.array([float(r.R(t["mixed"])) for t in rows])
                assert np.max(abs(g @ P @ probes - expected)) < 1e-12
    print("Collider pair coupling, Poisson solves and Green functions agree.")


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve())
