"""Exact theorem-field map for the observed Einstein implication.

This command checks the reference map against the actual theorem source and
replays bounded arithmetic from existing records. It does not certify an
unestablished physical premise by checking a path or a hash.
"""

import argparse
import hashlib
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
SMALL = Path("Lean/ObserverPatchHolography/EinsteinBranch/SmallBall.lean")
QUANT = Path("Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean")
COMP = Path("Lean/ObserverPatchHolography/EinsteinBranch/Composition.lean")
SPHERE = Path("model/candidate_laws/interval_echo_published_records/spherical_dust")
NATIVE = Path("code/matched_einstein_limit/source_implication/full_algebra")


def read_json(path):
    return json.loads((ROOT / path).read_text())


def small_fields():
    source = (ROOT / SMALL).read_text()
    block = source.split("structure SmallBallPremises where", 1)[1].split(
        "/-- Exact rest-frame", 1
    )[0]
    return re.findall(r"^  ([A-Za-z][A-Za-z0-9_]*)\s*:", block, re.M)


def run():
    fields = small_fields()
    expected = [
        "G",
        "ell",
        "stressContraction",
        "geometryContraction",
        "deltaBulkEntropy",
        "deltaArea",
        "G_pos",
        "ell_pos",
        "stationarity",
        "continuumKernel",
        "fixedVolumeArea",
    ]
    assert fields == expected, (
        "The proof contract changed; review the actual theorem before updating the map"
    )
    quant = (ROOT / QUANT).read_text()
    head = quant.split("theorem small_ball_tensor_bound", 1)[1].split(":= by", 1)[0]
    for hypothesis in ["hG", "hT", "hη", "hℓ", "heb", "hea", "hes", "hb", "ha", "hs"]:
        assert re.search(r"\(" + hypothesis + r"\b", head), hypothesis
    native = read_json(NATIVE / "certificate.json")
    gain = native["gain_interval"]
    assert gain[0] > 0
    entropy = {
        name: [
            float(a) for a in native["signed_transfers"][name].strip("[]").split(",")
        ]
        for name in ["ordinary_entropy", "pairing_entropy"]
    }
    assert all(x[0] > 0 for x in entropy.values())
    sphere = read_json(SPHERE / "clock_pairs/regions.json")
    frames = sphere["ten_frames"]
    assert len({x["frame"] for x in frames}) == 10
    # These numbers are enrolled numerical samples. The analytic source proof,
    # not this finite sample, establishes the uniform refinement estimates.
    comparison = [
        {
            "frame": x["frame"],
            "inverse_radius": x["inverse_radius"],
            "bulk_normalized_residual": x["entropy_over_r4"] - x["bulk_over_r4"],
            "area_normalized_residual": x["area_over_r4"] + x["bulk_over_r4"],
            "stationarity_normalized_residual": x["balance_over_r4"],
        }
        for x in frames
    ]
    required = [
        SMALL,
        QUANT,
        COMP,
        SPHERE / "PROOF.md",
        SPHERE / "clock_pairs/REFINEMENT.md",
        SPHERE / "clock_pairs/regions.py",
        SPHERE / "clock_pairs/regions.json",
        SPHERE / "clock_pairs/channel.py",
        SPHERE / "clock_pairs/registered_reference.py",
        SPHERE / "EXTERIOR_READER.md",
        SPHERE / "exterior_reader.json",
        NATIVE / "PROOF.md",
        NATIVE / "certificate.json",
        NATIVE / "reuse/retained_equilibrium/README.md",
        Path("code/matched_einstein_limit/source_implication/signed_transfers.py"),
        Path("code/matched_einstein_limit/source_implication/shared_radar/measure.py"),
    ]
    assert all((ROOT / p).is_file() for p in required)
    map_rows = [
        {
            "fields": ["G", "G_pos"],
            "sphere": "One positive ordinary-material calibration is frozen for the held stock. Its refinement error is O(ell2).",
            "native": "The radar entropy-area experiment measures a positive coefficient on its specified tetrahedron; G=1/(4eta) is the corresponding calibration in those survey units.",
            "requires_absolute_G_from_mechanism_for_row19": False,
        },
        {
            "fields": ["ell", "ell_pos", "deltaArea", "geometryContraction"],
            "sphere": "The independently read metric, tilted geodesic slice, proper-volume stop and boundary survey specify the same proper balls.",
            "native": "Twelve material range records reconstruct the selected survey tetrahedron. They do not by themselves identify its area with a shrinking geodesic-ball area or its curvature coefficient.",
        },
        {
            "fields": ["deltaBulkEntropy"],
            "sphere": "Complete endpoint-sign registers and their specified blank completion define the regional entropy. The same public addresses and old query laws survive refinement.",
            "native": "Complete head tomography supplies the first-law pairing of the declared full retained head register; it is a state variation on that finite observed algebra.",
        },
        {
            "fields": ["stressContraction", "continuumKernel"],
            "sphere": "Tagged-shell counts and the worldline action give rho*gamma2 independently. Permanent-pair quadrature gives s=2*pi*C_ell*Tuu+O(ell5).",
            "native": "The full modular source is measured. Its leading proper-ball coefficient as one stress contraction, uniformly on the same moving-frame and shrinking family, is not supplied by the stationary tetrahedral experiment.",
        },
        {
            "fields": ["stationarity"],
            "sphere": "The declared material, ordinary calibration, shell geometry and independent entropy/area estimates give residual O(ell5) for finite stock contrasts.",
            "native": "The calibrated faithful reference is stationary for the specified fixed-radar-volume first variations. This is credited on that region and preparation domain; it is not a finite-contrast or all-radius assertion.",
        },
        {
            "fields": ["fixedVolumeArea"],
            "sphere": "The independent proper-ball survey gives a=-C_ell*Guu+O(ell6).",
            "native": "No same-family proper-geodesic-ball expansion with the required vanishing normalized error follows from the finite tetrahedral area alone.",
        },
    ]
    assert set(sum([x["fields"] for x in map_rows], [])) == set(fields)
    return {
        "actual_small_ball_structure_fields": fields,
        "direct_tensor_theorem": "Quantitative.small_ball_tensor_bound",
        "direct_tensor_hypotheses": [
            "symmetric measured G and T",
            "positive common eta and ell",
            "nonnegative error bounds",
            "hb: |s_u-2*pi*C_ell*Tuu|<=eb",
            "ha: |a_u+C_ell*(Guu-Lambda)|<=ea",
            "hs: |s_u+eta*a_u|<=es",
            "the same source, region, reference and ten timelike frames",
        ],
        "limit_hypotheses": [
            "same-family normalized errors eb/ell4,ea/ell4,es/ell4 tend to zero",
            "eta tends to one nonzero ordinary value",
            "the measured stress and geometry have the stated common limits",
        ],
        "additional_composition_fields": {
            "constant_Lambda": "Ward, Bianchi, connected chart and vacuum reference when this conclusion is claimed",
            "dark_source": "the total modular source and gravitational stress are the same source at the frozen ordinary coupling",
        },
        "not_added_to_the_proof_contract": [
            "a fixed global C commuting with the microscopic native H",
            "C generating native exchange-clock time",
            "minimum Hilbert-Schmidt conserved completion",
            "absolute G derived from the mechanism for a held row19 prediction",
        ],
        "record_map": map_rows,
        "complete_spherical_chain": {
            "scope": "declared pressureless published-record construction, regular homogeneous interior and bounded boosts",
            "conclusion": "G_ab=8*pi*G*(Tordinary_ab+Toverlap_ab), with G=1/4 and Lambda=0 in its stated units",
            "uniform_proof": str(SPHERE / "clock_pairs/REFINEMENT.md"),
            "finite_samples_are_not_the_uniform_proof": comparison,
        },
        "native_finite_result_credited": {
            "ordinary_gain_interval": gain,
            "entropy_derivatives_nats": entropy,
            "scope": "the full-head stationary finite radar survey and its admitted source tangents",
        },
        "first_unsupported_native_interface": "One unchanged family of observer proper balls must carry the measured source entropy, its stress-kernel leading term and its geometric area coefficient. The finite tetrahedral source experiment does not identify that shared family.",
        "first_unestablished_named_physical_field_after_stipulating_the_domain": "SmallBallPremises.continuumKernel, or hb in the quantitative direct theorem",
        "sha256": {
            str(p): hashlib.sha256((ROOT / p).read_bytes()).hexdigest()
            for p in required
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        (HERE / "premises.json").write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads((HERE / "premises.json").read_text())
    print(
        "Actual SmallBall fields:",
        ", ".join(result["actual_small_ball_structure_fields"]),
    )
    print("Specified spherical chain: complete on its declared construction")
    print(
        "Native finite stationary source: credited; shared proper-ball/kernel interface not inferred"
    )
    print("No conserved-completion or exchange-clock generator premise added")


if __name__ == "__main__":
    main()
