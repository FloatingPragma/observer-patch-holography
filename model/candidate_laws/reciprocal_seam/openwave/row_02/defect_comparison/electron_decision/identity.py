"""Test the charged single-stock spin space and compare a commanded swap on two tagged births.

Run this module with --verify. --cache locates the signed catalogue and property
panel. --material locates the published Level 202 material shard.
"""
import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP
from .....particles.charge_shape_panel import PUBLIC, SHA
from .....thermal_probes.work.work_probe import observed
from ....row_01.regional_moments import calibrated_turns
from ....row_30.cross_level import level202_rows
from ...common_port import strict_components
from ...herald import quiet_return, require
from ..catalogue import CATALOGUE_SHA, FAMILIES, fetch_checked, sha256
from ..level202 import CERTIFICATE_SHA, original_certificate, MATERIAL
from ..two_speed_release.native_release import CERT_SHA, FOOTPRINT


HERE = Path(__file__).resolve().parent
REPLICAS = 16384
SEED = 202612020342


def read_preparations(cache, material):
    require(CERTIFICATE_SHA == CERT_SHA, "Material certificate changed")
    cert = original_certificate()
    for name in ("keys.u64", "neighbors.u32", "rows.u8", "core-mask.u8"):
        if not (material/name).exists():
            fetch_checked(material/name, MATERIAL + name, cert["inputs_sha256"][name])
    reader = level202_rows(material, cert)
    history = observed(reader)
    index = fetch_checked(cache/"catalogue.json", FAMILIES+"catalogue.json", CATALOGUE_SHA)
    files = json.loads(index.read_bytes())["files"]

    def selected(name):
        entry = files[name]
        archive = fetch_checked(cache/name, entry["url"], entry["sha256"])
        with gzip.open(archive, "rt") as stream:
            return [r for r in csv.DictReader(stream) if int(r["component_id"]) == FOOTPRINT]

    (receipt,) = selected("l202-receipts.csv.gz")
    named = tuple(int(receipt[k+"_offset"]) for k in ("source", "partner", "receiver"))
    source, held, receiver = named
    peers, source_row = reader(source)
    receive_peers, receive_row = reader(receiver)
    departure = int(receipt["source_route_slot"])
    arrival = int(receipt["receiver_slot"])
    require(source_row[22] == 1 and peers[departure] == receiver and receive_peers[arrival] == source
            and int(receive_row[37+arrival]) == int(receipt["incoming_byte"]) == 18,
            "Original third observer failed to confirm the booking")
    require((int(source_row[2]), int(source_row[29]), int(source_row[35]), int(source_row[36]))
            == (2, 50, 3, 2) and (receipt["active_axis"], receipt["partner_axis"]) == ("Z", "Y"),
            "Wrong native terminal experiment")

    seams = {frozenset((int(s["first_offset"]), int(s["second_offset"])))
             for s in selected("l202-seams.csv.gz")}
    require(len(seams) == 3 and frozenset((source, held)) in seams, "Wrong source footprint")
    births = []
    for active, partner in ((source, held), (1431127789, 1431127781)):
        require(frozenset((active, partner)) in seams, "Other birth is outside the footprint")
        (birth,) = [e for e in history(active)[2] if e[4]]
        rank, actual_partner, own, other, _ = birth
        require(actual_partner == partner and (rank, active, other, own, 1) in history(partner)[2]
                and all(e[4] == int(e[0] == rank) for e in history(partner)[2])
                and {own, other} == {0, 2}, "Mismatched original strict birth")
        births.append({"active": active, "partner": partner, "formation_rank": rank,
                       "sharp_loads": [own, other]})
    require(len({b[k] for b in births for k in ("active", "partner")}) == 4
            and [b["formation_rank"] for b in births] == [1, 13]
            and (2, births[1]["active"], 1, 2, 0) in history(source)[2] and quiet_return() == 47,
            "Independent pair births or enrolled bond changed")
    return named, births, {"catalogue": CATALOGUE_SHA, "material_certificate": CERT_SHA,
                           "native_inputs": {k: cert["inputs_sha256"][k] for k in
                                             ("keys.u64", "neighbors.u32", "rows.u8", "core-mask.u8")},
                           "seams": files["l202-seams.csv.gz"]["sha256"],
                           "receipts": files["l202-receipts.csv.gz"]["sha256"], "properties": SHA}


def property_readings(cache, named):
    panel = json.loads(fetch_checked(cache/"property-measurements.json", PUBLIC, SHA).read_bytes())["measurements"]
    def booking(rows):
        (result,) = [b for b in rows if b["board"] == "l202" and b["component_id"] == FOOTPRINT]
        return result
    charge = booking(panel["charge_panel"]["bookings"])
    colour = booking(panel["added_colour_panel"]["bookings"])
    require(tuple(charge[k+"_offset"] for k in ("source", "partner", "receiver")) == named
            and all(charge[k] == colour[k] for k in ("source", "partner", "receiver", "chart"))
            and charge["chart"] == 30 and charge["archived_terminal"] ==
            {"trial": 50, "active_axis": "Z", "partner_axis": "Y", "raw_joint": 3,
             "corrected_joint": 2, "branch": "lower", "incoming_byte": 18}
            and charge["new_idle_corrected_ZZ"] == {"original_seed_replayed_bits": 2,
                                                     "archived_setting_was_identical": False},
            "Property panel refers to a different source or detector")
    measured = charge["meter"]["lower"]
    _, weights, three_q = calibrated_turns()
    counts = np.asarray(measured["accepted_heralds_and_Y_plus_clicks"])
    slopes = measured["slopes_T3_Y"]
    require(counts.shape == (24, 2) and np.allclose(weights @ (2*counts[:,1]/counts[:,0]-1), sum(slopes))
            and np.isclose(panel["charge_panel"]["reference_calibration"]["coefficients_a_b"] @ np.array(slopes),
                           measured["sample_Q"]), "Charge pointer fails to reproduce the deposit")
    finite = colour["branches"]["lower"]["finite_colour_loop"]
    require(list(map(sum, zip(*finite["per_word_accepted_and_dark"], strict=True))) ==
            [finite["accepted"], finite["dark_count"]] == [65680, 0], "Colour meter count changed")
    return three_q, {"original_terminal": charge["archived_terminal"], "chart": charge["chart"],
                     "fresh_charge_and_colour_preparation": "idle corrected ZZ, lower active herald",
                     "charge_sample_code_units": measured["sample_Q"],
                     "charge_interval_simultaneous95": measured["simultaneous_95"],
                     "colour_dark_accepted": [finite["dark_count"], finite["accepted"]],
                     "code_triplet_weight_upper_simultaneous95": finite["code_colour_occupation_upper_95"]}


def fixed_charge_spin(three_q):
    indices = [i for i, n in enumerate(LOADS) if n == 1]
    q = sp.diag(*(sp.Rational(three_q[i], 3) for i in indices))
    space = (q + sp.eye(len(indices))).nullspace()
    require(len(space) == 1 and space[0] == sp.eye(len(indices))[:,indices.index(WEAK_DOWN)],
            "Lower fixed-charge sector has another degree of freedom")
    lo = space[0]
    up = sp.eye(len(indices))[:,indices.index(WEAK_UP)]
    x = up*lo.H + lo*up.H
    y = -sp.I*up*lo.H + sp.I*lo*up.H
    z = up*up.H - lo*lo.H
    eigencharges = [((op*lo).H * q * (op*lo))[0] for op in (x,y,z)]
    require(eigencharges == [0,0,-1], "Projected weak operations have changed")
    # A completely arbitrary single-stock amplitude compressed to this measured
    # eigenspace is one scalar times its projector, including charge-preserving turns.
    p = lo*lo.H
    a = sp.Matrix(len(indices), len(indices), sp.symbols("a:25"))
    require(p*a*p == (lo.H*a*lo)[0]*p, "Fixed-charge actions have nonscalar compression")
    return {"load_one_charge_eigenvalues": list(map(str, q.diagonal())),
            "minus_one_eigenspace_dimension": len(space),
            "charge_after_X_Y_Z_on_lower_code": list(map(int, eigencharges)),
            "scope": "A localized minus-one single stock supplies one charged internal alternative. "
                     "A spin doublet at fixed charge needs another degree of freedom on the same excitation."}


def swap_comparison(births):
    # Source and held indices for each independent two-stock formation.
    rhos = []
    for b in births:
        order = tuple(DOUBLE if n == 2 else VACANT for n in b["sharp_loads"])
        components = strict_components(*order)
        rhos.append(sum((v*v.H for v in components.values()), sp.zeros(4)))
    require(rhos[0] == rhos[1], "Independent strict outputs differ")
    rho = sp.kronecker_product(*rhos)
    swap = sp.eye(4)[:,[0,2,1,3]]
    antisymmetric = (sp.eye(4)-swap)/2
    # Exponentiate the native exchange projector on two load-one endpoints
    # at pi dwell. The contrast term is exactly zero on these inputs.
    require(antisymmetric**2 == antisymmetric and sp.eye(4)-2*antisymmetric == swap,
            "Native pi dwell differs from full-stock transposition")
    bright = (sp.eye(4)+swap)/2
    same_birth = sp.trace(rhos[0]*bright)
    require(same_birth == 0, "Internal antisymmetric preparation failed the material swap control")
    # Guard against interpreting this phase as a pair of equal minus-one charges.
    require(rhos[0][3,3] == 0 and rhos[0][0,0] == 0, "Same-birth equal charge components appeared")
    heralds = ("upper", "lower")
    rows = []
    weights = []
    for h, name in enumerate(heralds):
        for k, other in enumerate(heralds):
            # Read the two held originals, preserving the two other active singles.
            selected = [8*i+4*h+2*j+k for i in range(2) for j in range(2)]
            conditional = rho.extract(selected, selected)
            accepted = sp.trace(conditional)
            reading = sp.trace(conditional*bright)/accepted
            require(accepted == sp.Rational(1,4) and reading == (1 if h == k else sp.S.Half),
                    "Independent material exchange comparison differed")
            rows.append({"partner_heralds": [name, other], "active_components": [heralds[1-h],heralds[1-k]],
                         "herald_probability": str(accepted), "bright_given_herald": str(reading)})
            weights.extend((float(accepted*reading), float(accepted*(1-reading))))
    draws = np.random.Generator(np.random.PCG64(SEED)).multinomial(REPLICAS, weights).reshape(4,2)
    for row, (light, dark) in zip(rows, draws, strict=True):
        row.update({"simulated_bright": int(light), "simulated_dark": int(dark)})
    return {"commanded_seam": [b["active"] for b in births], "archived_enrolled_contact_rank": 2,
            "preparation": "Fresh matched full primary history, after rank 13 and before terminal booking. "
                           "The other endpoint of each original formation supplies its own Z herald.",
            "added_instrument": "A coherent path control compares idle and a single pi dwell of the "
                                "registered equal-load exchange projector on the enrolled bond, then reads path X.",
            "replicas": REPLICAS, "sampling_seed": SEED, "joint_herald_and_pointer_records": rows,
            "original_unheralded_birth_bright_probability_on_its_own_seam": str(same_birth),
            "two_minus_one_herald_probability_on_original_birth": str(rhos[0][3,3]),
            "scope": "This experiment measures the phase of the specified material gate. A continuum "
                     "statistics inference needs an independently identified spatial exchange of two "
                     "excitations and control of other path phases."}


def run(cache, material):
    named, births, hashes = read_preparations(cache, material)
    three_q, properties = property_readings(cache, named)
    return {"law": "Reciprocal Seam v3", "board": "l202", "component_id": FOOTPRINT,
            "inputs_sha256": hashes, "original_source_partner_receiver": named,
            "properties": properties, "two_independent_original_births": births,
            "fixed_charge_spin": fixed_charge_spin(three_q), "material_swap": swap_comparison(births),
            "physical_spin": None, "physical_exchange_statistics": None, "electron_identification": None}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--material", type=Path, required=True)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.dumps(run(args.cache, args.material), indent=2) + "\n"
    output = HERE / "identity.json"
    if args.verify:
        require(output.read_text() == result, "Electron identity receipt differs")
        print("Verified charge, colour, fixed-charge dimension and two-source material exchange")
    else:
        print(result, end="")
