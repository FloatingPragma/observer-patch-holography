"""Check the internal colour response implied by the sharp +e/3 L202 transfer.

From the RER root run
    python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_12.natural_single_colour
Pass --ldc PATH for an LDC checkout outside the sibling large-defect-collider directory.
The archived acquisition contains sharp charges and reciprocal electric transfers.
The colour response below is their finite implication on the registered material
code. The archive contains no colour interferometer acquisition for this booking.
"""

import argparse
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
from sympy import I, Rational, diag, eye, kronecker_product, sqrt, zeros

from ...electric import CHARGE_THIRDS, repair_terms, swap_term
from ...particles.standard_model.quark_channels import ANGLE, sheet


RUN = "level202-r7904"
RELEASE = "20261203-electric-seams-v1"
NATIVE_MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
RIM_RECEIPT = "0abde1f0105b666ac84129a22cdb63b3670795d8cbe5b63c1dca825b03175889"


def read_transfer(ldc):
    path = ldc / "docs/LSS/data/excitations" / f"{RUN}-rim-transfer.json"
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == RIM_RECEIPT
    report = json.loads(raw)
    assert (report["run"], report["release"], report["native_manifest_sha256"]) == (
        RUN,
        RELEASE,
        NATIVE_MANIFEST,
    )
    witness = report["archive"]["witnesses"]["named_lower"]
    control = report["commissioned"]["named_selective_control"]
    assert witness["component_id"] == control["component_id"] == 79044077650042
    stations = {s["row"]: s for s in witness["stations"]}
    route = witness["booked_routes"][2]
    a, b = control["booked_source_row"], control["booked_receiver_row"]
    assert (route["row"], route["peer"]) == (a, b) == (248, 251)
    for row, q in ((a, 1), (b, 0)):
        stock = stations[row]
        assert stock["initial_load"] == stock["settled_load"] == stock["payload"] == 1
        assert stock["initial_charge_thirds"] == stock["settled_charge_thirds"] == q
    assert [
        route[f] for f in ("primary_thirds", "outward_thirds", "returned_thirds")
    ] == [0, -1, 0]
    assert [
        route[f]
        for f in ("peer_primary_thirds", "peer_outward_thirds", "peer_returned_thirds")
    ] == [0, 1, 0]
    for arm, q, field in (("withhold", 0, 0), ("repair", 0, 0), ("exchange", 1, -1)):
        assert all(
            (s["receiver_charge_thirds"], s["source_to_receiver_field_thirds"])
            == (q, field)
            for s in control["arms"][arm]
        )
    return dict(
        component_id=witness["component_id"],
        source_row=a,
        receiver_row=b,
        source_material_port=route["material_port"],
        receiver_material_port=route["peer_material_port"],
        source_station=stations[a]["station"],
        receiver_station=stations[b]["station"],
    )


def colour_response():
    # The +e/3 charge eigenspace is exactly the colour register on this seven-stock code.
    projector = diag(*(int(q == 1) for q in CHARGE_THIRDS))
    assert projector == diag(0, 1, 1, 1, 0, 0, 0)
    assert (diag(*CHARGE_THIRDS) - eye(7)) * projector == zeros(7)
    # Row 251 initially held the neutral single, which is word 4. Restore both stocks and the link.
    for colour in (1, 2, 3):
        for other in range(len(CHARGE_THIRDS)):
            for left, right in ((colour, other), (other, colour)):
                (quiet,) = repair_terms(left, right, 0)
                assert (
                    quiet.left,
                    quiet.right,
                    quiet.flux,
                    quiet.amplitude,
                    quiet.collar,
                ) == (left, right, 0, 1, None)
        sent = swap_term(colour, 4, 0)
        assert (sent.left, sent.right, sent.flux, sent.amplitude) == (4, colour, -1, 1)
        recovered = swap_term(sent.left, sent.right, sent.flux)
        assert (
            recovered.left,
            recovered.right,
            recovered.flux,
            recovered.amplitude,
        ) == (colour, 4, 0, 1)

    generators = []
    for a, b in combinations((1, 2, 3), 2):
        entry = zeros(7)
        entry[a, b] = 1
        generators.extend(((entry + entry.T) / 2, (entry - entry.T) / (2 * I)))
    generators.extend(
        (diag(0, 1, -1, 0, 0, 0, 0) / 2, diag(0, 1, 1, -2, 0, 0, 0) / (2 * sqrt(3)))
    )
    assert sum((g * g for g in generators), zeros(7)) == Rational(4, 3) * projector

    gates, weights, centre, error = sheet()
    current = np.einsum(
        "p,pij->ij",
        weights,
        (gates - gates.conj().transpose(0, 2, 1)) / (2j * np.sin(ANGLE)),
    )
    assert np.max(np.abs(current - np.diag([1 / 3, 1 / 3, 1 / 3, 0, -1]))) < 1e-12
    z = np.exp(2j * np.pi / 3)
    assert (
        np.linalg.norm(centre[:3, :3] - z * np.eye(3), 2) < 3.59e-5 and error < 3.59e-5
    )

    # Both irreducible pair sectors have +2e/3 and the same centre. Only exchange resolves them.
    swap = zeros(9)
    for a, b in product(range(3), repeat=2):
        swap[3 * b + a, 3 * a + b] = 1
    odd, even = (eye(9) - swap) / 2, (eye(9) + swap) / 2
    pair = [
        kronecker_product(g[1:4, 1:4], eye(3)) + kronecker_product(eye(3), g[1:4, 1:4])
        for g in generators
    ]
    assert (
        sum((g * g for g in pair), zeros(9))
        == Rational(4, 3) * odd + Rational(10, 3) * even
    )
    return dict(
        native_single_dimension=projector.rank(),
        single_C2="4/3",
        ideal_centre_XY=["-1/2", "+sqrt(3)/2"],
        centre_compilation_operator_error=float(error),
        pair_odd_even_dimensions=[odd.rank(), even.rank()],
        pair_odd_even_C2=["4/3", "10/3"],
        pair_basis_product_odd=[str(p) for p in odd.diagonal()],
        independent_uniform_colours_odd=str(odd.trace() / 9),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    cli.add_argument(
        "--ldc",
        type=Path,
        default=Path(__file__).resolve().parents[6] / "large-defect-collider",
    )
    result = dict(
        release=RELEASE,
        run=RUN,
        native_manifest_sha256=NATIVE_MANIFEST,
        rim_receipt_sha256=RIM_RECEIPT,
        transfer=read_transfer(cli.parse_args().ldc),
        **colour_response(),
    )
    print(json.dumps(result, indent=2))
