"""A polarity-resolved material interferometer at the two receiver ports of the weighed source."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.linalg import expm

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ...gravity_submissions.receiver_ports import experiment as ports
from ...gravity_submissions.vacancy_direction import experiment as vacancy

HERE = Path(__file__).resolve().parent
GUIDE = (249, 254, 242)
DONORS = (251, 243)


def donor_row(folder):
    material = folder / "material"
    row = DONORS[1]

    def read(file, dtype, width):
        return np.memmap(material / file, mode="r", dtype=dtype).reshape(-1, width)[row]

    if sha256((folder / "manifest.json").read_bytes()).hexdigest() != ports.PIN:
        raise ValueError("The supplied archive is from a different run")
    return dict(
        key=int(read("keys.u64", "<u8", 1)[0]),
        neighbors=read("neighbors.u32", "<u4", 3).tolist(),
        reverse=read("reverse.u8", "u1", 3).tolist(),
        ports=read("rows.u8", "u1", 48)[4:7].tolist(),
        load=int(read("rows.u8", "u1", 48)[1]),
        electric=read("electric.i8", "i1", 8).tolist(),
        core=int(read("core-mask.u8", "u1", 1)[0]),
    )


def setup(rows):
    inventory = {u: (row["load"], row["electric"][6]) for u, row in rows.items()}
    assert [inventory[u] for u in GUIDE] == [(1, 1), (0, 0), (1, 1)]
    assert [inventory[u] for u in DONORS] == [(1, 0), (1, 0)]
    for u, v in [(249, 251), (242, 243), (249, 254), (242, 254)]:
        a, b = rows[u], rows[v]
        i, j = a["neighbors"].index(v), b["neighbors"].index(u)
        assert (a["reverse"][i], b["reverse"][j]) == (j, i)
        assert (
            a["core"]
            and b["core"]
            and a["ports"][i] >> 4 != 3
            and b["ports"][j] >> 4 != 3
        )
        assert a["electric"][i] != -128 and a["electric"][i] == -b["electric"][j]
        if v in DONORS:
            moved = swap_term(1, 4, a["electric"][i])
            assert (moved.left, moved.right, moved.flux - moved.prior_flux) == (
                4,
                1,
                -1,
            )


def charged_sector_checks(fluxes):
    charges = sorted(set(CHARGE_THIRDS))
    families = [
        [i for i, value in enumerate(CHARGE_THIRDS) if value == charge]
        for charge in charges
    ]
    for f in fluxes:
        for labels in families:
            for a in labels:
                for b in labels:
                    term = swap_term(a, b, f)
                    assert (term.left, term.right, term.flux) == (b, a, f)
                    (repair,) = repair_terms(a, b, f)
                    assert (repair.left, repair.right, repair.flux, repair.collar) == (
                        a,
                        b,
                        f,
                        None,
                    )
    return families


def native_hamiltonian(fluxes):
    words = [[0 if i == hole else 4 for i in range(3)] for hole in range(3)]
    h = sp.zeros(3)
    for j, word in enumerate(words):
        for k, f in enumerate(fluxes):
            a, b = word[k : k + 2]
            h[j, j] += sp.Rational(f) ** 2 / 18
            term = swap_term(a, b, f)
            assert term.flux == f
            if (a, b) != (b, a):
                h[j, j] += 8 * int(bool(a) != bool(b)) + sp.Rational(1, 2)
                other = word.copy()
                other[k : k + 2] = [term.left, term.right]
                h[words.index(other), j] -= sp.Rational(1, 2)
    return h


def compare(h):
    x = sp.diag(1, 0, -1)

    def bracket(a, b):
        return a * b - b * a

    def rho(z):
        return sp.Matrix([[1, z, 0], [z, 2, z], [0, z, 1]]) / 4

    left, center, right = sp.symbols("left center right", real=True)
    shifted = h + sp.diag(left, center, right)
    # u = sin²(t/2) = t²/4 + O(t⁴). D starts at zero with zero linear term.
    for z in (-1, 1):
        normalized = sp.expand(
            -2 * sp.trace(rho(z) * bracket(shifted, bracket(shifted, x)))
        )
        assert sp.simplify(normalized + z * (left - right) / 2) == 0
    observations = {}
    # Control is labelled in contact units. The original native law is delta = 0.
    for delta in (0, 1, -1):
        a = np.array(h + delta * x, dtype=float)
        t = 1 / 64
        evol = expm(-1j * t * a)
        u = np.sin(t / 2) ** 2
        outputs = []
        for z in (-1, 1):
            evolved = evol @ np.array(rho(z), dtype=float) @ evol.conj().T
            outputs.append(np.trace(evolved @ np.diag([1, 0, -1])).real)
        score = (outputs[0] - outputs[1]) / (2 * u)
        expected = float(delta)
        assert abs(score - expected) < 0.01
        observations[str(delta)] = round(float(score), 10)
    return observations


def run(archive):
    src = ports.original
    chart, owners, edges, words, h, _, selectors = src.meter.chamber(archive)
    assert chart["manifest_sha256"] == ports.PIN
    original = json.loads((ports.HERE / "three_incident_faces.json").read_text())
    extra = json.loads((HERE / "donor_243.json").read_text())
    if archive is not None:
        folder = archive / chart["release"] / "observations" / chart["run"]
        assert ports.acquire(folder) == original and donor_row(folder) == extra
    rows = {int(k): v for k, v in original.items()} | {243: extra}
    setup(rows)
    fields = vacancy.incoming(chart, owners, edges, words, original)
    held, _, energy, _, _ = src.source_mixtures(h, selectors)
    signed = [Q(v) for v in held[0] - held[1]]
    assert sum(signed) == 0 and Q(energy) > 0
    assert sum(w * f * f for w, f in zip(signed, fields[3], strict=True)) == Q(
        7, 59049
    ) * Q(energy)
    all_fluxes = set(f for readings in fields.values() for f in readings)
    families = charged_sector_checks(all_fluxes)
    h0 = native_hamiltonian([0, 0])
    for f in all_fluxes:
        # 249 → 254 is +f, 254 → 242 is +f as the donor currents are opposite.
        assert native_hamiltonian([f, f]) - h0 == sp.Rational(f) ** 2 / 9 * sp.eye(3)
    assert len(fields[3]) == len(words) == 30
    return dict(
        manifest_sha256=ports.PIN,
        run=chart["run"],
        guide=GUIDE,
        side_donors=DONORS,
        source_words=len(words),
        checked_field_marks=sorted(fields),
        distinct_incident_flux_values=len(all_fluxes),
        weighed_source_contrast_contact_units=round(float(energy), 14),
        charged_incident_variance_per_weighed_energy_at_mark_3="7/59049",
        equal_charge_label_groups=families,
        native_directional_contrast="0 at all exposures",
        control_exposure=1 / 64,
        normalized_parity_scores_by_half_endpoint_drop=compare(h0),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise ValueError("Use normal Python assertion checks")
    result = json.loads(json.dumps(run(args.archive)))
    if args.verify:
        if result != json.loads((HERE / "result.json").read_text()):
            raise ValueError("Bounded evidence disagrees with the stored receipt")
        print(
            "Verified the neutral guide, signed drop calibration, and all native source branches."
        )
    else:
        print(json.dumps(result, indent=2))
