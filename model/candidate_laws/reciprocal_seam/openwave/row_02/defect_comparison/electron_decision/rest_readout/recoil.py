"""Opposed tangent-plane impulses and recoil calorimetry on the original free charge."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

if not __package__:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[8]))
from model.candidate_laws.reciprocal_seam_history.inputs import archive_data, science_module
import sys

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.csgraph import laplacian
from scipy.sparse.linalg import expm_multiply

HERE = Path(__file__).resolve().parent
RESEARCH = next(p for p in HERE.parents if (p/"Lean/Geometry").is_dir())

FIXTURE = 4293383343
SAMPLES = 2**23
SEED = 429338334320261202
# A rational approximation to the lower-curvature eigenaxis in the raw chart.
# The orientation came from operator inspection. The independent calorimeter
# uses new replica banks on this disclosed, fixed axis and its perpendicular.
E1 = np.array([2., 3.])/sqrt(13)
E2 = np.array([-3., 2.])/sqrt(13)


def apparatus():
    graph = science_module("birth_exchange_audit").graph
    raw = (archive_data() /"compact-cells.json").read_bytes()
    receipt = json.loads((HERE.parent/"chamber.json").read_bytes())
    assert sha256(raw).hexdigest() == receipt["input_sha256"]["compact-cells.json"]
    geom = json.loads(raw)
    case = next(c for c in geom["cases"] if c["id"] == FIXTURE)
    size, edges = graph(case, geom["internal"], radius=5)
    a,b = np.asarray(edges).T
    adj = coo_matrix((np.ones(2*len(a)),(np.r_[a,b],np.r_[b,a])),shape=(size,size))
    h = laplacian(adj).tocsr()/2
    assert size == 552 and len(edges) == 1437 and max(h.diagonal()) == 3
    externa = a//12 != b//12
    u,v = a[externa], b[externa]
    assert len(set(np.r_[u,v])) == 2*len(u) == 114
    x = np.repeat([cell["tangent"][:2] for cell in case["cells"]],12,axis=0)
    assert case["cells"][0]["offset"] == 1431127786
    return case, x, h, u, v, sha256(raw).hexdigest()


def flight(h, launch, exposure):
    current = expm_multiply(-1j*exposure*h,launch)
    # Independent local polynomial expansion. The half-Laplacian is positive
    # and bounded by maximum vertex degree (6); its centered norm is ≤3.
    centered = h-3*eye(h.shape[0],format="csr")
    term = launch.astype(complex)
    approx = term.copy()
    norm_bound = 1.
    for n in range(1,82):
        term = (-1j*exposure/n)*(centered@term)
        approx += term
        norm_bound *= 3*exposure/n
    approx *= np.exp(-3j*exposure)
    tail_bound = norm_bound*(3*exposure/82)/(1-3*exposure/83)
    assert tail_bound < 1e-33
    np.testing.assert_allclose(current,approx,atol=2e-11,rtol=0)
    return current


def gradient_reference(x, u, v, axis, rng):
    # A balanced same-stock pair across an individual surveyed seam reads both
    # quadratures of the phase difference. Reversing phase uses the exact
    # adjoint unitary. These meters calibrate native phase per tangent unit.
    offsets = (x[v]-x[u])@axis
    n = 65536
    bound = sqrt(2*log(2*8*len(u)/.01)/n)
    readings = []
    for sign in (-1,1):
        phases = sign*offsets
        p = (1+np.c_[np.cos(phases),np.sin(phases)])/2
        hits = rng.binomial(n,np.clip(p,0,1))
        error = float(np.max(abs(2*hits/n-1-(2*p-1))))
        assert error < bound
        readings.append({"sign": sign,"trials_per_quadrature": n,"xy_bright_by_gateway": hits.tolist(),
                         "max_coordinate_discrepancy": error})
    return {"axis": axis.tolist(),"max_phase_magnitude": float(np.max(abs(offsets))),
            "simultaneous_99_coordinate_radius": bound,"seam_references": readings}


def phase_work(psi, x, h, u, v, axis, admission, rng):
    energies, probabilities, banks, radii = [], [], [], []
    for sign in (-1,0,1):
        transformed = psi*np.exp(1j*sign*(x@axis))
        energy = float(np.vdot(transformed,h@transformed).real)
        probability = float(np.sum(abs(transformed[u]-transformed[v])**2)/2)
        accepted = int(rng.binomial(SAMPLES,admission))
        odd = int(rng.binomial(accepted,np.clip(probability,0,1)))
        # Simultaneous over 4 preparations, 2 directions and 3 signed kicks.
        margin = sqrt(log(2*24/.01)/(2*accepted))
        energies.append(energy)
        probabilities.append(probability)
        banks.append({"gradient": sign, "issued_births_or_controls": SAMPLES,
                      "accepted": accepted, "summed_external_odd_clicks": odd})
        radii.append(margin)
    # Interior contacts have precisely the same Born weights after all three
    # kicks, since both ends receive the same phase. Only the disjoint boundary
    # seam projectors enter the work difference. Each trial has at most one hit.
    weights = np.array([.5,-1,.5])
    expected = float(weights@energies)
    np.testing.assert_allclose(weights@probabilities,expected,atol=1e-13)
    cov = np.real(np.conj(psi[u])*psi[v])
    np.testing.assert_allclose(expected,cov@(1-np.cos((x[v]-x[u])@axis)),atol=2e-13)
    value = float(weights@np.array([b["summed_external_odd_clicks"]/b["accepted"] for b in banks]))
    width = float(abs(weights)@radii)
    assert abs(value-expected) < width
    return {"gradient_direction":axis.tolist(),"replica_banks":banks, "exact_energy_by_kick":energies,
            "opposed_recoil_energy_from_clicks":value,"simultaneous_99_interval":[value-width,value+width],
            "finite_operator_opposed_recoil_energy":expected}


def run():
    case,x,h,u,v,digest = apparatus()
    n = len(x)
    entrance = case["source"]["gateway"]
    partner = 12*case["partner_cell"]+case["partner"]["gateway"]
    singlet = np.zeros(n)
    singlet[[entrance,partner]] = [1/sqrt(2),-1/sqrt(2)]
    herald = np.eye(n)[entrance]
    rng = np.random.default_rng(SEED)
    calib = [gradient_reference(x,u,v,axis,rng) for axis in (E1,E2)]
    arms = []
    for name,launch,t,accept in (("untouched_pair",singlet,4,1.),
                                ("upper_partner_herald_lower",herald,4,.5),
                                ("same_lower_at_launch",herald,0,.5),
                                ("uniform_charged_reference",np.ones(n)/sqrt(n),4,1.)):
        psi = flight(h,launch,t)
        cov = (psi[u].conj()*psi[v]).real
        displacement = x[v]-x[u]
        curvature = displacement.T@(cov[:,None]*displacement)
        values = np.linalg.eigvalsh(curvature)
        records = [phase_work(psi,x,h,u,v,axis,accept,rng) for axis in (E1,E2)]
        low,high = [r["simultaneous_99_interval"] for r in records]
        if name == "untouched_pair":
            assert max(low[1],high[1]) < 0
        elif name == "upper_partner_herald_lower":
            assert low[1] < 0 < high[0]
        elif name == "uniform_charged_reference":
            assert min(low[0],high[0]) > 0
        else:
            assert all(bounds[0] < 0 < bounds[1] for bounds in (low,high))
        arms.append({"source":name,"release_exposure":t,"unconditional_source_admission":accept,
                     "recoil_curvature_tangent_axes":curvature.tolist(),
                     "curvature_principal_values":values.tolist(),"opposed_kicks":records})
    return {"fixture":FIXTURE,"source":case["formation"]["source_offset"],
            "partner":case["formation"]["partner_offset"],"receiver":case["formation"]["receiver_offset"],
            "geometry_sha256":digest,"seed":SEED,"wiring":[n,len(u)],"gradient_calibration":calib,
            "controls_and_original_releases":arms,"unit":"native homogeneous exchange energy",
            "source_scope":"Four free upper-background exchange exposures from the actual mouths. Added phase pulses only at the recoil comparison. Each terminal survey uses independent replicas.",
            "dictionary_test":"An impulse translating a mechanical momentum distribution and a positive relativistic free energy sqrt(R^2+c^2 |p|^2) imply nonnegative opposed work by convexity, independently of mean momentum, R, particle speed, additive energy offset and common positive unit changes.",
            "undetermined":"Physical momentum-transfer and total bulk energy attachment, absolute rest energy, electron identity. Nonlinear coordinate-dependent impulses, internal potential response, constrained guided motion or a different effective generator are outside this negative test."}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true")
    args = p.parse_args()
    result = json.dumps(run(),indent=2)+"\n"
    store = HERE/"recoil.json"
    if args.write:
        store.write_text(result)
    else:
        assert store.read_text() == result
    print("Verified native opposed recoil work on the unaltered flight, partner-tagged lower and two controls.")
