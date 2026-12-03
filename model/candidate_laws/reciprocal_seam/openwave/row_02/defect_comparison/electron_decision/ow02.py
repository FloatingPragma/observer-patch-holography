"""Run the OW-02 held-out two-source survey with a no-conversion lower-charge control."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

if not __package__:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[7]))
from model.candidate_laws.reciprocal_seam_history.inputs import tile_bytes

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import laplacian
from scipy.sparse.linalg import expm_multiply

from criterion import product, survey

HERE = Path(__file__).resolve().parent
SHOTS = 262144
SEED = 2026120204293383343


def run():
    criterion_path = HERE / "criterion.json"
    geometry_bytes = tile_bytes()
    criterion = json.loads(criterion_path.read_bytes())
    assert sha256(geometry_bytes).hexdigest() == criterion["inputs_sha256"]["compact-cells.json"]
    geometry = json.loads(geometry_bytes)
    assert criterion["sources"][0]["footprint"] == 4293383343
    case = next(c for c in geometry["cases"] if c["id"] == criterion["sources"][0]["footprint"])
    owners = {c["offset"]: i for i, c in enumerate(case["cells"])}
    size = 12*len(owners)
    seams = [(12*i+a,12*i+b) for i in owners.values() for a,b in geometry["internal"]]
    seams += [(12*i+a,12*j+b) for i,a,j,b in case["gateways"]]
    assert len(seams) == criterion["joined_seams"]
    point, held = [], []
    for record in criterion["sources"]:
        base = 12*owners[record["source"]]
        point.append({(base+record["source_gateway"],): 1})
        held.append({(base+int(p),): v for p,v in record["accepted_integer_amplitudes_by_local_port"].items()})
    arms = {"blank": {(): 1}, "held_A": held[0], "held_B": held[1], "held_AB": product(*held),
            "unswapped_lower_A": point[0], "unswapped_lower_B": point[1],
            "unswapped_lower_AB": product(*point)}
    rng = np.random.default_rng(SEED)
    width = sqrt(len(seams)*log(2*len(arms)/0.01)/(2*SHOTS))
    readings = {}
    for name, ket in arms.items():
        probabilities, mean, variance = survey(ket, seams)
        counts = rng.binomial(SHOTS,[float(p) for p in probabilities])
        observed = int(sum(counts))/SHOTS
        readings[name] = {"mean": str(mean), "variance": str(variance),
                          "accepted_copies_per_seam": SHOTS,
                          "positive_seam_counts": {str(i): int(n) for i,n in enumerate(counts) if n},
                          "energy_reading": observed, "simultaneous_99": [max(0,observed-width), observed+width]}
    assert [(readings[k]["mean"], readings[k]["variance"]) for k in arms] == [
        ("0","0"), ("3","0"), ("3","0"), ("6","0"), ("3","3/2"), ("3","3/2"), ("6","3")]
    # Commit the unit from the first held charge. The second cell and its joint
    # output never enter the calibration. The matched all-upper blank is exactly zero.
    single, joint = readings["held_A"], readings["held_AB"]
    exact_anchor_joint = [511*x/3 for x in joint["simultaneous_99"]]
    sampled_anchor_joint = [511*joint["simultaneous_99"][0]/single["simultaneous_99"][1],
                            511*joint["simultaneous_99"][1]/single["simultaneous_99"][0]]
    assert exact_anchor_joint[0] < 1022 < exact_anchor_joint[1]
    assert sampled_anchor_joint[0] < 1022 < sampled_anchor_joint[1]
    # An independent terminal-position comparison on the two source-A
    # preparations separates sharp localization from their identical means.
    a,b = np.array(seams).T
    adj = coo_matrix((np.ones(2*len(seams)), (np.r_[a,b],np.r_[b,a])),shape=(size,size))
    h = laplacian(adj).tocsr()/2
    source_cell = owners[criterion["sources"][0]["source"]]
    outside = np.arange(size)//12 != source_cell
    flight = {}
    for name, admission in (("held_A", 1/6), ("unswapped_lower_A", 1/2)):
        ket = np.zeros(size)
        for (i,), coefficient in arms[name].items():
            ket[i] = coefficient
        ket /= np.linalg.norm(ket)
        moving = expm_multiply(-1j*h,ket)
        probability = float(np.linalg.norm(moving[outside])**2)
        if name == "held_A":
            np.testing.assert_allclose(h@ket,3*ket,atol=1e-13)
            assert probability < 1e-25
            probability = 0
        else:
            assert probability > 0.01
        admitted = int(rng.binomial(SHOTS,admission))
        flight[name] = {"incoming_births": SHOTS, "admissions": admitted,
                        "outside_source_cell_clicks": int(rng.binomial(admitted,probability)),
                        "conditional_outside_probability": probability}
    return {"fixture": case["id"], "second_fixture": criterion["sources"][1]["footprint"],
            "source": criterion["sources"][0]["source"], "receiver": case["formation"]["receiver_offset"],
            "criterion_receipt_sha256": sha256(criterion_path.read_bytes()).hexdigest(),
            "unit": "homogeneous weak-upper exchange units", "seed": SEED,
            "arms": readings, "seams": len(seams), "anchor_keV_assigned_once": 511,
            "exact_predicted_joint_keV": 1022, "joint_keV_using_exact_single": 511*joint["energy_reading"]/3,
            "joint_99_using_exact_single": exact_anchor_joint,
            "joint_keV_using_measured_single": 511*joint["energy_reading"]/single["energy_reading"],
            "joint_99_using_measured_single": sampled_anchor_joint,
            "terminal_cell_comparison_at_one_free_exposure": flight,
            "native_primary_control": "../two_speed_release/native-release.json",
            "native_formation_work_ambiguity": "../../neutral-pair-threshold.json",
            "status": "Held instrument passes localization and additivity. Physical mass of the native weak-lower excitation is undetermined."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    receipt = json.dumps(run(),indent=2)+"\n"
    path = HERE/"ow02.json"
    if args.write:
        path.write_text(receipt)
    else:
        assert receipt == path.read_text()
    print("Verified fresh OW-02 single and held-out joint readings, unswapped controls and terminal positions.")
