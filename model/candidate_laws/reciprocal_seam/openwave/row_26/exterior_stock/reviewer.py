"""Independently propagate source flux and exponentiate each material Hamiltonian."""

import json
from pathlib import Path

import mpmath as mp
import sympy as sp

from ...row_27.tagged_clock_survey.material_scattering import experiment as source

HERE = Path(__file__).resolve().parent


def check():
    if not __debug__:
        raise ValueError("Run with assertions enabled.")
    receipt = json.loads((HERE / "result.json").read_text())
    chart, nodes, contacts, words, h, _, selectors = source.meter.chamber(None)
    assert chart["manifest_sha256"] == receipt["manifest_sha256"]
    held, equal, energy, _, _ = source.source_mixtures(h, selectors)
    faces = chart["faces"] + [[249, 254, 242, 197, 205, 202]]
    edges = sorted(
        {tuple(sorted((a, b))) for f in faces for a, b in zip(f, f[1:] + f[:1])}
    )
    matrix = sp.zeros(len(faces), len(edges))
    for i, f in enumerate(faces):
        for a, b in zip(f, f[1:] + f[:1]):
            matrix[i, edges.index(tuple(sorted((a, b))))] = 1 if a < b else -1
    kernel = matrix.T * matrix / 9
    start = sp.zeros(len(edges), len(words))
    initial = {(a, b): v for a, b, v in chart["electric"]}
    extra = json.loads(
        (
            HERE.parents[1]
            / "gravity_submissions/receiver_ports/three_incident_faces.json"
        ).read_text()
    )
    for i, (a, b) in enumerate(edges):
        if (a, b) in initial:
            value = initial[a, b]
        else:
            row = extra[str(a)]
            value = row["electric"][row["neighbors"].index(b)]
        for j in range(len(words)):
            start[i, j] = value
    for j, (_, values) in enumerate(words):
        for (i, k), v in zip(contacts, values, strict=True):
            a, b = nodes[i], nodes[k]
            bond = tuple(sorted((a, b)))
            if bond in edges:
                start[edges.index(bond), j] = v if a < b else -v
    previous, field = start, start
    mp.mp.dps = 65

    def mpq(x):
        return mp.mpf(int(x.p)) / int(x.q)

    for mark in range(9):
        row = receipt["field_advances"].get(str(mark))
        if row:
            f_values = field.row(edges.index((249, 254)))
            assert len(set(f_values)) == row["distinct_incident_fluxes"]
            variances = f_values.applyfunc(lambda f: f**2)
            assert (
                str((variances * (held[0] - held[1]))[0] / energy)
                == row["flux_second_moment_contrast_per_energy"]
            )
            kernels = {}
            long_crossings = {}
            for f in set(f_values):
                # First basis word holds the stock at 249, second at 254.
                f = mpq(f)
                generator = mp.matrix(
                    [[f**2 / 18, -mp.mpf("0.5")], [-mp.mpf("0.5"), (f - 1) ** 2 / 18]]
                )
                unitary = mp.expm(-mp.j * mp.pi / 2 * generator)
                assert abs(abs(unitary[1, 0]) ** 2 - abs(unitary[0, 1]) ** 2) < mp.mpf(
                    "1e-60"
                )
                positions = []
                for parity in (1, -1):
                    v = unitary * mp.matrix([1, parity]) / mp.sqrt(2)
                    positions.append(abs(v[0]) ** 2 - abs(v[1]) ** 2)
                assert abs(sum(positions)) < mp.mpf("1e-60")
                kernels[f] = abs(unitary[1, 0]) ** 2, positions[0]
                if mark == 6:
                    long_crossings[f] = abs((unitary**256)[1, 0]) ** 2
            for pair, prefix in [(held, ""), (equal, "equal_energy_")]:
                for i, key in enumerate(
                    ("crossing_difference", "even_parity_position_difference")
                ):
                    prediction = sum(
                        mpq(w) * kernels[mpq(f)][i]
                        for f, w in zip(f_values, pair[0] - pair[1], strict=True)
                    )
                    lo, hi = map(mp.mpf, row[prefix + key + "_at_half_reference"])
                    assert lo <= prediction <= hi
            if mark == 6:
                long = receipt["long_dwell_at_sixth_advance"]
                assert long["calibrated_quarter_turns"] == 256
                for pair, key in [
                    (held, "held_crossing_difference"),
                    (equal, "equal_energy_crossing_difference"),
                ]:
                    prediction = sum(
                        mpq(w) * long_crossings[mpq(f)]
                        for f, w in zip(f_values, pair[0] - pair[1], strict=True)
                    )
                    lo, hi = map(mp.mpf, long[key])
                    assert lo <= prediction <= hi
        previous, field = field, 2 * field - previous - kernel * field
    print(
        "Independent incidence propagation and two-word matrix exponentials reproduce the stock records."
    )


if __name__ == "__main__":
    check()
