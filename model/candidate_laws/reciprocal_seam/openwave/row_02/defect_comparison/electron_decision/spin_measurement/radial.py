"""Radial weak-projector comparison on the received stock in a held twelve-port cell."""

import argparse
from hashlib import sha256
from collections import deque
from itertools import combinations
import json
from pathlib import Path

if not __package__:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[8]))
from model.candidate_laws.reciprocal_seam_history.inputs import tile_bytes
import sys

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
RESEARCH = next(p for p in HERE.parents if (p / "Lean/Geometry").is_dir())
sys.path.insert(0, str(RESEARCH))
from model.experiments.joined_seam.current_epoch import CELL_SEAMS, oriented_cell_frames
from model.experiments.joined_seam.replay import KAPPA, WEAK_DOWN

PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def rounded(value):
    return round(float(value), 12)


def geometry(edges, slow):
    """Orient all twenty triangles outwards in the declared geometric frame."""
    bonds = set(tuple(sorted(e)) for e in edges)
    triangles = []
    for a, b, c in combinations(range(12), 3):
        if {(a, b), (b, c), (a, c)} <= bonds:
            if float(slow[:, [a, b, c]].det()) < 0:
                b, c = c, b
            triangles.append((a, b, c))
    assert len(triangles) == 20 and len(bonds) == 30
    return triangles


def compensated_turn(values, perm, field):
    """Transport the root phase using the actual projected hoppings on edges."""
    factors = {0: field.one}
    pending = deque([0])
    while pending:
        a = pending.popleft()
        for b, hopping in enumerate(values[a]):
            if hopping == field.zero:
                continue
            target = factors[a]*hopping/values[perm[a]][perm[b]]
            if b in factors:
                assert factors[b] == target
            else:
                factors[b] = target
                pending.append(b)
    assert len(factors) == 12
    return [factors[i] for i in range(12)]


def certify_band(frame, sign, edges, faces, turns):
    """Exact filtered hopping in the field of twentieth roots of unity.

    At each site take the (unnormalized) first column of its selected
    projector as the basis vector. These vectors have nonzero norm on all
    twelve sites. This avoids choosing twelve independent square roots.
    """
    field = sp.QQ.cyclotomic_field(20)
    z = field.unit  # embedding z = exp(i*pi/10)
    imaginary = z**5
    golden = z**2 + z**18
    sqrt5 = 2*golden - 1
    phi = (1 + sign*sqrt5)/2
    radius = z + z**19 if sign == 1 else z**3 + z**17
    assert radius**2 == 1 + phi**2 and imaginary**2 == -field.one
    symbol = (1 + sign*sp.sqrt(5))/2
    coordinates = {sp.S.Zero: field.zero, sp.S.One: field.one, -sp.S.One: -field.one,
                   symbol: phi, -symbol: -phi}
    columns = []
    for port in range(12):
        x, y, axial = [coordinates[sp.expand(n)] for n in frame[:, port]]
        diagonal = (1 + axial/radius)/2
        off_down, off_up = (x + imaginary*y)/(2*radius), (x - imaginary*y)/(2*radius)
        assert diagonal != field.zero and diagonal**2 + off_down*off_up == diagonal
        columns.append((diagonal, off_down, off_up))
    values = [[field.zero for _ in range(12)] for _ in range(12)]
    for i, j in edges:
        for a, b in [(i, j), (j, i)]:
            left, _, left_conj = columns[a]
            right, right_off, _ = columns[b]
            values[a][b] = (left*right + left_conj*right_off)/left
    link_magnitude = sign*phi/radius
    face_number = 1 if sign == 1 else 7
    for a, b, c in faces:
        holonomy = values[a][b]*values[b][c]*values[c][a]
        assert holonomy == link_magnitude**3 * z**face_number
    r, s = turns
    lift_r, lift_s = [compensated_turn(values, p, field) for p in turns]
    for i in range(12):
        assert r[s[i]] == s[r[i]]
        assert lift_s[i]*lift_r[s[i]] == -lift_r[i]*lift_s[r[i]]
    matrix = DomainMatrix(values, (12, 12), field)
    identity = DomainMatrix.eye(12, field).to_dense()
    roots = [(5 + sign*sqrt5)/2, golden - 1, -golden]
    multiplicities = [2, 4, 6] if sign == 1 else [2, 6, 4]
    polynomial = identity
    for eig in roots:
        polynomial *= matrix - identity.scalarmul(eig)
    assert polynomial.is_zero_matrix
    # The distinct-root polynomial, dimension, trace and trace-square
    # determine all three multiplicities (a nonsingular Vandermonde system).
    power = identity
    for k in range(3):
        trace = sum(power.rep.to_ddm()[j][j] for j in range(12))
        assert trace == sum(n*eig**k for n, eig in zip(multiplicities, roots))
        power *= matrix
    return multiplicities


def measure(setting, frame, edges, faces, turns, arrival, entry):
    """Build each selected link as an overlap of two measured port rays."""
    sign = 1 if setting == "geometry" else -1
    root = sp.sqrt(5)
    exact = frame.T
    norm2 = sp.simplify(exact.row(0).dot(exact.row(0)))
    dot = sign/root
    adjacency = sp.zeros(12)
    for a, b in edges:
        adjacency[a, b] = adjacency[b, a] = 1
        assert sp.simplify(exact.row(a).dot(exact.row(b))/norm2 - dot) == 0
    # First and second moments fix the induced two-dimensional receiver and
    # every column of its eigen-equation without choosing spinor phases.
    assert (sp.ones(1, 12)*exact).applyfunc(sp.simplify).is_zero_matrix
    assert (exact.T*exact - 4*norm2*sp.eye(3)).applyfunc(sp.simplify).is_zero_matrix
    assert (adjacency*exact - sign*root*exact).applyfunc(sp.simplify).is_zero_matrix
    certified_multiplicities = certify_band(frame, sign, edges, faces, turns)
    directions = np.array(exact, dtype=float)/np.sqrt(float(norm2))
    projectors = (np.eye(2) + np.einsum("ia,abc->ibc", directions, PAULI))/2
    rays = np.stack([np.linalg.eigh(p)[1][:, -1] for p in projectors])
    np.testing.assert_allclose(projectors, np.einsum("ia,ib->iab", rays, rays.conj()), atol=1e-13)
    # A monitored transfer followed by a yes on the next port takes a vector
    # to P_next P_here times that vector. Gauge phases in each ray cancel
    # from both a closed triangle product and a terminal charge probability.
    loop_ids = []
    multiples = {"geometry": 1, "native_weak": 7}
    predicted_angle = np.pi*multiples[setting]/10
    for a, b, c in faces:
        overlap = np.trace(projectors[a] @ projectors[b] @ projectors[c])
        # Pauli trace gives 4 times the complex number as 1+3 dot+i det.
        cross = np.linalg.det(directions[[a, b, c]])
        np.testing.assert_allclose(overlap*4, 1 + 3*float(dot) + 1j*cross, atol=1e-13)
        np.testing.assert_allclose(np.angle(overlap), predicted_angle, atol=1e-13)
        loop_ids.append([a, b, c])
    # Compression of the exchange band in the continuously monitored ideal
    # limit. This is a second, declared instrument using those projectors.
    hopping = np.array(adjacency, dtype=float)*(rays.conj() @ rays.T)
    energies = np.linalg.eigvalsh((5*KAPPA + 2.5)*np.eye(12) - hopping/2)
    levels, multiplicities = np.unique(np.round(energies, 9), return_counts=True)
    top = (5 + sign*root)/2
    band = rays.conj()/np.sqrt(6)
    np.testing.assert_allclose(band.conj().T @ band, np.eye(2), atol=1e-13)
    np.testing.assert_allclose(hopping @ band, float(top)*band, atol=1e-13)
    assert list(multiplicities) == certified_multiplicities
    np.testing.assert_allclose(levels[0], 5*KAPPA + 2.5 - float(top)/2, atol=1e-9)
    # Negative-charge tests use the one COMMON charge reference of the source
    # experiment. It is never locally realigned to force the result to −1.
    lower_frequency = projectors[:, 1, 1].real
    compressed = band.conj().T @ (lower_frequency[:, None]*band)
    np.testing.assert_allclose(compressed, np.diag([1/3, 2/3]), atol=1e-13)
    entered = float(lower_frequency[entry])
    point_to_band = float(np.vdot(band[entry], band[entry]).real)
    np.testing.assert_allclose(point_to_band, 1/6, atol=1e-13)
    # Ordinary lower hopping and a sharp lower-charge filter at every address
    # retain identical rays on every seam, giving unit triangular overlap.
    ordinary_lower = np.array([[0, 0], [0, 1]])
    assert np.trace(ordinary_lower @ ordinary_lower @ ordinary_lower) == 1
    return {
        "radial_projectors": setting, "adjacent_directions_dot": str(dot),
        "next_radial_yes_after_one_unfiltered_native_seam_swap":
            {"exact": str(sp.simplify((1+dot)/2)), "probability": rounded((1+float(dot))/2)},
        "ordered_faces": loop_ids, "oriented_phase_per_face_radians": f"{multiples[setting]}*pi/10",
        "principal_face_phase_sum_over_two_pi": multiples[setting],
        "orthogonal_half_turn_order_phase_from_selected_links_on_all_ports": "-1",
        "half_turn_order_bright_probability_given_same_terminal_conditions": 0,
        "triangle_return_probability_with_three_yes_filters": rounded(abs(overlap)**2),
        "interference_cross_term_per_initial_triangle_start_real_imag":
            [rounded(overlap.real), rounded(overlap.imag)],
        "chamber_energy_levels_numerical": [float(x) for x in levels],
        "chamber_multiplicities_exact": certified_multiplicities,
        "lowest_energy_exact": str(sp.simplify(5*KAPPA + sp.Rational(5, 2) - top/2)),
        "original_lower_charge_click_on_individual_radial_rays_min_max":
            list(map(rounded, [min(lower_frequency), max(lower_frequency)])),
        "original_lower_charge_click_on_lowest_band_exact_min_max": ["1/3", "2/3"],
        "lower_stock_at_chamber_entry_passes_radial_reader": rounded(entered),
        "conditional_lowest_band_admission_from_that_port": "1/6",
        "joint_receiver_arrival_radial_and_band_probability_per_birth": rounded(arrival*entered*point_to_band),
    }


def run():
    paths = [HERE.parent/"chamber.json", HERE.parent/"identity.json"]
    raw_inputs = {p.name: p.read_bytes() for p in paths}
    raw_inputs["compact-cells.json"] = tile_bytes()
    input_data = {name: json.loads(raw) for name, raw in raw_inputs.items()}
    chamber = input_data["chamber.json"]
    identity = input_data["identity.json"]
    assert chamber["fixture"] == identity["component_id"] == 4293383343
    assert chamber["chamber"] == 1431127699 and chamber["entry"] == 0
    assert chamber["receiver"] == [1431127787, 1]
    assert WEAK_DOWN == 5 and identity["fixed_charge_spin"]["load_one_charge_eigenvalues"][-2:] == ["0", "-1"]
    edges = input_data["compact-cells.json"]["internal"]
    assert {tuple(sorted(e)) for e in edges} == {tuple(sorted(e)) for e in CELL_SEAMS}
    slow, fast = oriented_cell_frames()
    faces = geometry(edges, slow)
    points = [tuple(slow[:, i]) for i in range(12)]
    turns = [[points.index(tuple(axis @ slow[:, i])) for i in range(12)]
             for axis in (sp.diag(1, -1, -1), sp.diag(-1, 1, -1))]
    banks = [measure(name, frame, edges, faces, turns, chamber["receiver_arrival_probability"], chamber["entry"])
             for name, frame in [("geometry", slow), ("native_weak", fast)]]
    return {
        "component_id": chamber["fixture"], "weak_lower_receiver": chamber["receiver"],
        "evacuated_chamber": chamber["chamber"], "entry_port": chamber["entry"],
        "input_sha256": {name: sha256(raw).hexdigest() for name, raw in raw_inputs.items()},
        "all_external_connections": "held during the chamber measurement",
        "perpendicular_geometric_half_turn_port_maps": turns,
        "phase_convention": "Sum the Arg in (-pi,pi] of tr(P_a P_b P_c) in the outward slow-frame orientation. Reversing orientation negates each angle; the summed phases are fluxes of the imposed projector texture.",
        "instrument": "Material swaps on face edges followed by coherent yes-or-fail radial projectors. The slow-frame weak analyzers and address-conditioned projectors are supplied controls. The fast-frame rays follow the native port current. The compressed H is the ideal continuously selected (Zeno) generator.",
        "unfiltered_fixed_lower_control": {"face_phase_radians": 0, "charge_minus_one_probability": 1},
        "settings": banks,
        "scope": "Finite model probabilities and spectral calculations conditioned on the named stock. These projectors were not measured in the native release. A face reading between selected transfers does not establish a spontaneously carried field or physical spin on the unmeasured free stock.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    receipt = json.dumps(run(), indent=2) + "\n"
    out = HERE/"radial.json"
    if args.verify:
        assert out.read_text() == receipt, "Radial-filter receipt differs."
    else:
        out.write_text(receipt)
    print("Verified all oriented face phases, both lowest bands and the fixed-charge receiver.")
