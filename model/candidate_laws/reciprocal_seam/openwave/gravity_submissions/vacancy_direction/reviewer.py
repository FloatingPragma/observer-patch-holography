"""Reconstruct both incident fluxes and vacancy probabilities from the pinned chart."""

import json
from math import log, sqrt
from pathlib import Path

import mpmath as mp
import sympy as sp

from ...row_27.tagged_clock_survey.material_scattering import experiment as source

HERE = Path(__file__).resolve().parent


def check():
    receipt = json.loads((HERE / "result.json").read_text())
    chart, owners, contacts, words, h, _, selectors = source.meter.chamber(None)
    snapshot = json.loads(
        (HERE.parent / "receiver_ports/three_incident_faces.json").read_text()
    )
    faces = chart["faces"] + [[249, 254, 242, 197, 205, 202]]
    edges = sorted(
        {
            tuple(sorted((u, v)))
            for face in faces
            for u, v in zip(face, face[1:] + face[:1])
        }
    )
    incidence = sp.zeros(len(faces), len(edges))
    for i, face in enumerate(faces):
        for a, b in zip(face, face[1:] + face[:1]):
            incidence[i, edges.index(tuple(sorted((a, b))))] = sp.sign(b - a)
    raw = {(a, b): v for a, b, v in chart["electric"]}
    flux = sp.zeros(len(edges), len(words))
    for i, (a, b) in enumerate(edges):
        baseline = raw.get((a, b))
        if baseline is None:
            site = snapshot[str(a)]
            baseline = site["electric"][site["neighbors"].index(b)]
        for j, (_, components) in enumerate(words):
            flux[i, j] = baseline
            for (u, v), value in zip(contacts, components, strict=True):
                q, r = owners[u], owners[v]
                if tuple(sorted((q, r))) == (a, b):
                    flux[i, j] = sp.sign(r - q) * value
    held, equal, energy, _, _ = source.source_mixtures(h, selectors)
    assert str(energy) == receipt["independent_contact_energy_difference"]
    mp.mp.dps = 50
    previous = flux
    step = 2 * sp.eye(len(edges)) - incidence.T * incidence / 9

    def number(value):
        return mp.mpf(int(value.p)) / int(value.q)

    for turn in range(9):
        if str(turn) in receipt["appointments"]:
            # Both oriented edges have the outer donor at their lower-index end.
            left = list(flux.row(edges.index((249, 254))))
            right = list(flux.row(edges.index((242, 254))))
            assert all(
                left_flux == -right_flux
                for left_flux, right_flux in zip(left, right, strict=True)
            )
            for count in (1, 256):
                probabilities = {}
                for v in set(left + right):
                    f = number(v)
                    matrix = mp.matrix(
                        [
                            [f * f / 18, -mp.mpf("0.5")],
                            [-mp.mpf("0.5"), (f - 1) ** 2 / 18],
                        ]
                    )
                    probabilities[v] = (
                        abs(mp.expm(-mp.j * matrix * mp.pi / 2 * count)[1, 0]) ** 2
                    )
                for name, (plus, minus) in (("weighed", held), ("equal_energy", equal)):
                    row = receipt["appointments"][str(turn)][str(count)][name]
                    result = 0
                    cubic = 0
                    for w, left_flux, right_flux in zip(
                        plus - minus, left, right, strict=True
                    ):
                        p, q = probabilities[left_flux], probabilities[right_flux]
                        first = p - (1 - p) * q
                        second = (1 - q) * p - q
                        result += number(w) * (first + second) / 2
                        # Coefficient of t^6 from the cosine series, with t^6 = 64u^3+O(u^4).
                        dl, dr = [
                            1 + ((1 - 2 * s) / 18) ** 2 for s in (left_flux, right_flux)
                        ]
                        cubic += 64 * w * (dl**2 - dr**2) / 1440
                    lo, hi = map(mp.mpf, row["signed_direction_change"])
                    assert lo <= result <= hi
                    assert str(cubic) == row["coefficient_of_u_cubed"]
                    if "simulated_counts" in row:
                        bank = row["simulated_counts"]
                        n = bank["N_per_order_per_arm"]
                        counts = bank["counts"]
                        assert all(sum(order) == n for arm in counts for order in arm)
                        observed = sum(
                            sign * (a - b)
                            for sign, arm in zip((1, -1), counts)
                            for a, b, _ in arm
                        ) / (2 * n)
                        assert observed == bank["sample_contrast"]
                        error = sqrt(2 * log(400) / n) + 1e-12
                        assert bank["simultaneous_99_interval"] == [
                            observed - error,
                            observed + error,
                        ]
                        assert observed - error < result < observed + error
        previous, flux = flux, step * flux - previous
    print(
        "Verified both oriented ports, both source switches, both bookings, and counted intervals."
    )


if __name__ == "__main__":
    check()
