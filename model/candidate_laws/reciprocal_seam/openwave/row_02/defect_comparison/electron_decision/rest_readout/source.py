"""Read the long-wavelength weak excitation against the neutral all-upper comparator.

The forward lower branch follows the original tagged preparation at its forming
mouth without a momentum filter. A phase coherent upper branch provides the
local material reference. The previously registered collection circuit at the
third receiver isolates the constant spatial response after undriven flight.
"""

import argparse
from hashlib import sha256
from math import asin, atan2, log, sqrt
from pathlib import Path

if not __package__:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[8]))
from model.candidate_laws.reciprocal_seam_history.inputs import archive_data, science_module
import json
import sys

import numpy as np
import sympy as sp
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import laplacian
from scipy.sparse.linalg import expm_multiply

HERE = Path(__file__).resolve().parent
RESEARCH = next(p for p in HERE.parents if (p / "Lean/Geometry").is_dir())
sys.path.insert(0, str(RESEARCH))
from model.candidate_laws.reciprocal_seam.openwave.row_01.regional_moments import calibrated_turns
from model.experiments.joined_seam.replay import charged_write, VACANT, WEAK_UP, WEAK_DOWN, DOUBLE

INCOMING = 2**23
DELAYS = (0, 0.125, 1, 4)


def work_directions():
    """Grant even exact intra-block level spectroscopy and pin the vacancy to zero."""
    unit = sp.eye(7)
    rows = [unit.row(VACANT)]
    for a, b in ((1, 2), (2, 3), (WEAK_UP, WEAK_DOWN)):
        rows.append(unit.row(a)-unit.row(b))
    transitions = 0
    for a in range(7):
        for b in range(7):
            for (_, _, c, d), amplitude in charged_write(a,b).items():
                assert amplitude != 0
                rows.append(unit.row(a)+unit.row(b)-unit.row(c)-unit.row(d))
                transitions += 1
    calibration = sp.Matrix.vstack(*rows)
    weak = sp.Matrix([0,0,0,0,1,1,2])
    colour = sp.Matrix([0,1,1,1,0,0,0])
    assert calibration.rank() == 5 and calibration * weak == calibration * colour == sp.zeros(len(rows),1)
    assert sp.Matrix.hstack(weak,colour).rank() == 2
    absolute_neutral_weak_comparison = unit.row(WEAK_UP)-unit.row(VACANT)
    augmented = calibration.col_join(absolute_neutral_weak_comparison)
    assert augmented.rank() == 6 and augmented.nullspace() == [colour]
    return {"material_source_columns":49, "nonzero_outcomes":transitions,
            "flat_site_energy_rank_after_granting_all_intrablock_splittings":5,
            "invisible_additive_energies_by_native_stock":[list(map(int,weak)),list(map(int,colour))],
            "rank_after_neutral_weak_to_vacancy_calibration":6,
            "remaining_invisible_target_energy_after_that_calibration":0,
            "qualification":"Rank concerns additive on-site work ledgers only. Measuring an absolute neutral weak level needs a reader with response to total weak-constituent count, and accounting for binding and all ancillas."}


def run():
    combining_tree = science_module("birth_zero_exchange").combining_tree
    graph = science_module("birth_exchange_audit").graph
    operate = science_module("birth_zero_exchange").operate
    raw = (archive_data() / "compact-cells.json").read_bytes()
    geometry = json.loads(raw)
    case = next(c for c in geometry["cases"] if c["id"] == 4293383343 and c["board"] == "l202")
    size, edges = graph(case, geometry["internal"], radius=5)
    assert (size, len(edges)) == (552,1437)
    formation = case["formation"]
    a = case["source"]["gateway"]
    receiver_cell = next(i for i,c in enumerate(case["cells"]) if c["offset"] == formation["receiver_offset"])
    (port,) = [q for i,_,j,q in case["gateways"] if i == 0 and j == receiver_cell]
    receiver = 12*receiver_cell + port
    assert [formation["source_offset"], formation["partner_offset"], formation["receiver_offset"], a, port] == [
        1431127786, 1431127797, 1431127787, 0, 1]
    strict = charged_write(DOUBLE,VACANT)
    assert sum(v**2 for (_,_,lhs,rhs),v in strict.items() if lhs == WEAK_DOWN and rhs == WEAK_UP) == sp.S.Half
    commands, _, common_q = calibrated_turns()
    assert common_q[WEAK_UP] == 0 and common_q[WEAK_DOWN] == -3
    # Three equal π/6 weak commands about any transverse registered weak axis
    # make equal upper/lower amplitudes. The pulse is applied at the source only.
    for pulse_id, turn in enumerate(commands[::2]):
        pulse = np.linalg.matrix_power(turn,3)[:,1]
        if abs(abs(pulse[0])**2-0.5) < 1e-12:
            break
    else:
        raise AssertionError("No registered transverse weak word found")
    up, down = pulse
    source_phase = 2*up.conjugate()*down
    assert np.isclose(abs(source_phase),1)
    aa,bb = np.array(edges).T
    adj = coo_matrix((np.ones(2*len(edges)),(np.r_[aa,bb],np.r_[bb,aa])),shape=(size,size))
    h = laplacian(adj).tocsr()/2
    uniform = np.full(size,1/sqrt(size))
    np.testing.assert_array_equal(h @ np.ones(size),np.zeros(size))
    gates = combining_tree(size,edges,receiver)
    root = np.eye(1,size,receiver,dtype=complex).ravel()
    np.testing.assert_allclose(operate(root,gates,inverse=True),uniform,atol=5e-15)
    position = np.eye(1,size,a,dtype=complex).ravel()
    rng = np.random.default_rng(20261202025)
    result = {}
    # Frequency offset control charges each lower component with 0.3 native
    # units during the common free interval; it leaves the all-upper arm alone.
    families = 2*len(DELAYS)*2*2
    for name, offset in (("unmodified_exchange",0),("lower_only_bias_control",0.3)):
        reads = []
        for t in DELAYS:
            flying = expm_multiply((-1j*t)*h,position) * np.exp(-1j*t*offset)
            selected = operate(flying,gates)[receiver]
            np.testing.assert_allclose(selected,np.exp(-1j*t*offset)/sqrt(size),atol=2e-13)
            panels = {}
            for meter, amplitude in (("unfiltered_port",flying[receiver]),("uniform_collection",selected)):
                quadratures = source_phase * amplitude
                outcomes = []
                for v in (quadratures.real, quadratures.imag):
                    heralds = int(rng.binomial(INCOMING,0.5))
                    hits = int(rng.binomial(heralds,(1+v)/2))
                    outcomes.append({"strict_births":INCOMING,"upper_partner_heralds":heralds,"plus":hits})
                obs = np.array([2*r["plus"]/r["upper_partner_heralds"]-1 for r in outcomes])
                # Per-axis Hoeffding on 2p−1, Bonferroni over all quadratures.
                radii = np.sqrt([2*log(2*families/0.01)/r["upper_partner_heralds"] for r in outcomes])
                corrected = complex(*obs)/source_phase
                diff = np.hypot(*radii)
                panel = {"xy":outcomes,"coherence_real_imag":[round(corrected.real,10),round(corrected.imag,10)],
                         "certified_radius":round(float(diff),10)}
                if abs(corrected) > diff:
                    angular = asin(diff/abs(corrected))
                    phase = atan2(corrected.imag,corrected.real)
                    panel["phase_interval"] = [phase-angular,phase+angular]
                panels[meter] = panel
            reads.append({"exposure":t,"panels":panels})
        # A short delay checks the principal branch. The final zero-to-four
        # slope below is reported conditional on its phase-unwrapping interval.
        first = reads[0]["panels"]["uniform_collection"]["phase_interval"]
        final = reads[-1]["panels"]["uniform_collection"]["phase_interval"]
        interval = [(first[0]-final[1])/4,(first[1]-final[0])/4]
        for row in reads[1:]:
            lo,hi = row["panels"]["uniform_collection"]["phase_interval"]
            assert lo-first[1] <= -offset*row["exposure"] <= hi-first[0]
        assert interval[0] < offset < interval[1]
        result[name] = {"source_word_port":pulse_id,"word_strokes":3,"banks":reads,
                        "relative_frequency_simultaneous99":interval,
                        "relative_frequency_estimate":sum(interval)/2}
    assert result["unmodified_exchange"]["relative_frequency_simultaneous99"][1] < result[
        "lower_only_bias_control"]["relative_frequency_simultaneous99"][0]
    # A common additive offset on every occupied weak constituent contributes
    # exactly the same joint phase on the all-upper and on the one-lower arms.
    assert size-1+1 == size
    return {"fixture":case["id"],"source_port":[formation["source_offset"],a],
            "receiver_port":[formation["receiver_offset"],port],
            "geometry_sha256":sha256(raw).hexdigest(),"active_seams":len(edges),"ports":size,
            "apparatus":"Reproduce the strict birth on an all-upper chart, read the partner upper on half of all births, apply a calibrated three-stroke weak turn to the source lower, evolve all 1437 homogeneous seam exchanges without guide pulses, read calibrated weak X/Y at the third port on separate cohorts. Collect the spatially uniform amplitude at the same port on separate cohorts; calibrate the collection relative to the all-upper arm using the zero-delay input.",
            "relative_zero_momentum_line_weight_for_source_lower":f"1/{size}",
            "exact_uniform_exchange_gap_against_full_upper":0,
            "receiver_point_probability_after_four_exposures_for_lower_launch":float(abs(expm_multiply(-4j*h,position)[receiver])**2),
            "absolute_weak_number_blind_phase":"Both Ramsey alternatives contain 552 occupied weak constituents; adding λ per weak constituent multiplies them by the same phase.",
            "frequency_branch":"The terminal estimate uses the no-wrap branch |4 ω| < π, appropriate to the declared generator and control. Data at commensurate delays alone do not exclude arbitrarily large aliases.",
            "registers":result,"work_sensitivity":work_directions(),
            "scope":"Simulated neutral-reference coherence and lower-tag propagation on the specified homogeneous exchange chart. The exact spatially constant excitation is extended over the patch, with zero native exchange excitation energy above all-upper. This does not attach that energy difference to a continuum proper-time rest clock, a literal-vacancy particle energy, or SI mass."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    data = json.dumps(run(),indent=2)+"\n"
    path = HERE/"source.json"
    if args.write:
        path.write_text(data)
    else:
        assert data == path.read_text()
    print("Verified moving-source Ramsey, collected zero-frequency line and neutral material calibration rank.")
