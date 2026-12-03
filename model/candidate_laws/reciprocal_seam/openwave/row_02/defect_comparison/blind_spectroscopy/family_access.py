"""Test whether three native gateway probes span a family band and how exchange transports it."""

import argparse
import hashlib
import json
from pathlib import Path

if not __package__:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[7]))
from model.candidate_laws.reciprocal_seam_history.inputs import tile_bytes

import numpy as np
from scipy.linalg import eigh, eigvalsh
import sympy as sp

from model.executable_model import carrier

HERE = Path(__file__).resolve().parent
RELEASE_SHA = "5b2dd1d617b3b8d2d4d9a3ac8e63960f9452390faf55b7cd200ec60a483b3413"


def check(condition, error):
    if not condition:
        raise ValueError(error)


def projector(internal):
    native = sp.Matrix(carrier.cell().adjacency().toarray().astype(int))
    edges = {tuple(sorted(pair)) for pair in internal}
    check(edges == {(a,b) for a in range(12) for b in range(a+1,12) if native[a,b]},
          "The released material graph differs from the 12-port carrier")
    eye, r = sp.eye(12), sp.sqrt(5)
    raw = (native - 5*eye) * (native + eye) * (native + r*eye) / ((r-5)*(r+1)*2*r)
    table = {x: sp.simplify(x) for x in set(raw)}
    p = raw.applyfunc(table.__getitem__)
    check(p**2 == p and p.T == p and p.trace() == 3, "Wrong band projector")
    check(native*p == r*p and all(p[q,q] == sp.Rational(1,4) for q in range(12)), "Wrong band")
    return p


def star_edges(case, internal):
    cells = case["cells"]
    star = [i for i,c in enumerate(cells) if c["ring"] <= 1]
    check(star == [0,1,2,3], "Expected one source and three first neighbours")
    edges = [(12*i+a,12*i+b) for i in star for a,b in internal]
    outward = []
    for i,p,j,q in case["gateways"]:
        if i in star and j in star:
            edges.append((12*i+p,12*j+q))
            if i == 0:
                outward.append((p,j,q))
            elif j == 0:
                outward.append((q,i,p))
    check(sorted(x[1] for x in outward) == [1,2,3], "Each source mouth must lead to its own neighbour")
    check(sorted(x[0] for x in outward) == sorted(cells[0]["mouths"]), "Incomplete source wiring")
    return edges, outward


def cyclic_aperture(case, p, v, edges):
    """Separate observable invariant subspaces by exact irreducible polynomials of 2H."""
    laplacian = sp.zeros(48)
    for a,b in edges:
        laplacian[a,a] += 1
        laplacian[b,b] += 1
        laplacian[a,b] -= 1
        laplacian[b,a] -= 1
    x = sp.Symbol("x")
    field = sp.QQ.algebraic_field(sp.sqrt(5))
    factors = sp.factor_list(laplacian.charpoly(x).as_expr(), x, extension=sp.sqrt(5))[1]
    native_matrix = laplacian.to_DM(field)
    source = v.col_join(sp.zeros(36,3)).to_DM(field)
    receiver = case["formation"]["receiver_offset"]
    receiver_index = next(i for i,c in enumerate(case["cells"][:4]) if c["offset"] == receiver)
    check(receiver_index > 0, "The booked receiving station must differ from source")
    receiver_ports = case["cells"][receiver_index]["mouths"]
    receiver_columns = sp.zeros(48,3)
    receiver_columns[12*receiver_index:12*(receiver_index+1),:] = p.extract(range(12), receiver_ports)
    receiver_aperture = receiver_columns.T.to_DM(field)

    degree_sum = sum(int(sp.degree(f,x)) for f,_ in factors)
    powers = [source]
    for _ in range(degree_sum):
        powers.append(native_matrix * powers[-1])
    minimal_squarefree = sp.prod(f for f,_ in factors)
    answer = []
    for polynomial, multiplicity in factors:
        degree = int(sp.degree(polynomial, x))
        others = sp.Poly(sp.cancel(minimal_squarefree/polynomial), x, extension=sp.sqrt(5))
        # Q(2H) annihilates every other eigenspace, and is invertible on
        # the eigenvalues belonging to this factor. All retained conjugate
        # roots have the same residue rank over this coefficient field.
        filtered = source * field.zero
        for (power,), coefficient in others.terms():
            filtered += powers[power] * field.from_sympy(coefficient)
        orbit = [filtered]
        for _ in range(1,degree):
            orbit.append(native_matrix * orbit[-1])
        blocks = orbit[0].hstack(*orbit[1:])
        dimension = blocks.rank()
        check(dimension % degree == 0 and dimension <= degree*multiplicity, "Inconsistent residue rank")
        # If all of the first d moments vanish then every transfer residue
        # in this factor vanishes by the Vandermonde identity.
        receives = not (receiver_aperture * blocks).is_zero_matrix
        if receives:
            check(dimension > 0, "Receiver reading without a source excitation")
        roots = (sp.nroots(polynomial, maxsteps=100) if degree > 1 else
                 [-sp.Poly(polynomial,x).nth(0)])
        answer.append({"minimal_factor_for_twice_exchange_energy":str(polynomial),
                       "full_eigenspace_multiplicity_per_root":int(multiplicity),
                       "source_cyclic_dimension":dimension,
                       "source_residue_rank_per_root":dimension//degree,
                       "booked_receiver_has_nonzero_transfer_residue_per_root":receives,
                       "distinct_exchange_energies":sorted(round(float(a)/2,9) for a in roots)})
    direct = powers[0].hstack(*powers[1:-1]).rank()
    check(direct == sum(f["source_cyclic_dimension"] for f in answer),
          "Independent Krylov rank disagrees with spectral factors")
    return {"booked_receiver":receiver, "minimal_source_cyclic_dimension":direct,
            "source_visible_distinct_frequencies":sum(len(f["distinct_exchange_energies"]) for f in answer
                                                       if f["source_cyclic_dimension"]),
            "distinct_frequencies_with_receiver_residue":sum(len(f["distinct_exchange_energies"]) for f in answer
                                                      if f["booked_receiver_has_nonzero_transfer_residue_per_root"]),
            "squarefree_spectral_factors":answer}


def case_test(case, internal, p):
    edges, outward = star_edges(case, internal)
    mouths = sorted(x[0] for x in outward)
    g = p.extract(mouths, mouths)
    determinant = sp.simplify(g.det())
    check(determinant > 0, "Projected mouths fail to span this band")
    # V contains the three projected launch columns in the home cell. A new
    # amplitude first enters another cell only through its facing port.
    v = p.extract(range(12), mouths)
    raw_out = sp.zeros(36, 3)
    for source_port, neighbour, facing_port in outward:
        raw_out[12*(neighbour-1)+facing_port, :] = -v[source_port,:]/2
    arrivals = raw_out.T * raw_out
    in_band = raw_out.T * sp.diag(p,p,p) * raw_out
    check(arrivals == g**2/4 and in_band == arrivals/4 and arrivals.det() > 0,
          "Gateway leakage identity failed")

    # With a closed three-dimensional domain one phase measurement predicts
    # the second. The actual finite open graph supplies an independent propagation.
    g_num = np.array(g, dtype=float)
    p_num = np.array(p, dtype=float)
    launches = np.zeros((48,3))
    launches[:12] = np.array(v, dtype=float)
    home_isometry = launches @ np.linalg.inv(np.linalg.cholesky(g_num).T)
    h = np.zeros((48,48))
    for a,b in edges:
        h[a,a] += .5
        h[b,b] += .5
        h[a,b] -= .5
        h[b,a] -= .5
    values, vectors = eigh(h)
    def evolution(t):
        return vectors @ (np.exp(-1j*t*values)[:,None] * (vectors.T @ home_isometry))
    t = .25
    first = evolution(t)
    first_return = home_isometry.T @ first
    second_return = home_isometry.T @ evolution(2*t)
    delta = np.linalg.norm(second_return-first_return@first_return, ord=2)
    escaped = eigvalsh(np.eye(3) - first_return.conj().T @ first_return)
    transferred = first[12:]
    w = transferred.conj().T @ transferred
    detected = transferred.conj().T @ np.kron(np.eye(3), p_num) @ transferred
    maximum_minimum = eigvalsh(detected, w)
    check(np.linalg.eigvalsh(w).min() > 0 and delta > 1e-6, "Open-star control did not distinguish escape")
    check(0 <= maximum_minimum.min() <= maximum_minimum.max() <= 1, "Invalid acceptance ratios")
    clock_gap = (5-np.sqrt(5))/2
    local_vals, local_vecs = eigh(h[:12,:12] - np.diag([.5 if q in mouths else 0 for q in range(12)]))
    isolated = local_vecs @ (np.exp(-1j*t*local_vals)[:,None] * (local_vecs.T @ home_isometry[:12]))
    check(np.allclose(home_isometry[:12].T@isolated, np.exp(-1j*t*clock_gap)*np.eye(3), atol=1e-12, rtol=0),
          "Closed-cell scalar clock control failed")
    return {"board":case["board"], "footprint":case["id"], "source":case["formation"]["source_offset"],
            "outward_seams":[[src,case["cells"][n]["offset"],dst] for src,n,dst in sorted(outward)],
            "projected_gateway_gram_determinant":str(determinant),
            "outgoing_first_order_rank":3,
            "neighbour_band_fraction_of_leading_arrival_probability":"1/4",
            "quarter_exposure_neighbour_band_fraction_range": [round(float(x),8) for x in maximum_minimum[[0,-1]]],
            "quarter_exposure_probability_outside_home_probe_sector_range": [round(float(x),8) for x in escaped[[0,-1]]],
            "quarter_to_half_exposure_home_return_prediction_operator_error":round(float(delta),8),
            "source_cyclic_aperture":cyclic_aperture(case,p,v,edges)}


def run(path):
    raw = tile_bytes(path)
    check(hashlib.sha256(raw).hexdigest() == RELEASE_SHA, "Released tile register changed")
    fixture = json.loads(raw)
    p = projector(fixture["internal"])
    cases = [case_test(c,fixture["internal"],p) for c in fixture["cases"]]
    return {
        "construction":"Six registered material stars. Spectral projectors are from the native cell; propagation is the commissioned homogeneous open exchange on the radius-one cut. All controls are exact or deterministic finite-matrix computations.",
        "input_sha256":RELEASE_SHA,
        "tagged_native_spectroscopy_receipts":None,
        "isolated_cell_control":{"band_dimension":3,"minimal_source_cyclic_dimension":3,"independent_clock_lines":1,
                                 "clock_gap":"(5-sqrt(5))/2","receiver_transfer_residue_with_contacts_closed":0},
        "source_aperture":"Three projected gateway launch vectors form a basis. When a tagged three-dimensional sector is closed, measure G=V†V and R(t)=V†U(t)V by coherent in-phase and quadrature comparisons. The eigenvalues of G^-1 R(t) are the three propagation eigenphases with their multiplicities, independent of the probe basis. Predict R(2t)=R(t)G^-1 R(t).",
        "comparison_domain":"For a full unitary evolution, equality R(t)†G^-1R(t)=G tests closure of the sampled sector at that time. A transport test must include destinations or a controlled rest preparation. Use an independently bounded frequency window and a distinct clock duration to resolve phase winding. A pole's rest mass additionally requires momentum and a physical energy reference.",
        "cases":cases,
        "obstruction":"For a band launch in the home cell, its leading nonzero arrival intensity in the three neighbours has only one quarter in their corresponding bare bands. Three quarters reaches the orthogonal port modes; reopening the same raw band at each endpoint does not preserve a three-family matter code under this exchange.",
        "prospective_observation":"Replicate the same charge-tagged, rest-selected excitation. Probe three independent projected gateways against a phase reference, verify closure or account for escaped channels, and predict a later-time return on withheld settings. Compare source and receiver line residues with handed current, spin and charge readouts. Separate elementary poles would then require both independent rest calibration and matter attachment."
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tile", type=Path, default=None, help="Optional original compact-cell table; defaults to the authenticated RER wiring")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    text = json.dumps(run(args.tile), indent=2, ensure_ascii=False) + "\n"
    output = HERE/"family-access.json"
    if args.verify:
        check(text == output.read_text(), "Family-access receipt differs")
        print("Verified aperture rank, isolated clock and outgoing family fractions at all six material stars.")
    else:
        output.write_text(text)
