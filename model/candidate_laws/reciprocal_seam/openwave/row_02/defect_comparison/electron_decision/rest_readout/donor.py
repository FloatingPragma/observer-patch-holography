"""Test whether a native neutral-stock donor can calibrate an absolute weak/vacancy gap."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

HERE = Path(__file__).resolve().parent


def run():
    route_file = HERE.parent/"chamber.json"
    chamber = json.loads(route_file.read_bytes())
    ledger_file = HERE.parents[2]/"neutral-pair-threshold.json"
    ledgers = json.loads(ledger_file.read_bytes())["work_completions_in_apparatus_gaps"]
    # The two alternatives are |upper at donor, vacancy at target> and its
    # reciprocal. Before and after the separator there is one weak constituent.
    # The rest ledger acts during the entire comparison, even on parked paths.
    contact = np.array([[8.5,-0.5],[-0.5,8.5]])
    target = np.diag([0,1])
    initial = np.array([1,0])
    rng = np.random.default_rng(429338334316)
    cases = []
    for bias in (0,0.3):
        outputs = []
        for book in ledgers:
            energies = list(map(float,book["vacuum_referenced_stock_energies"]))
            register = np.diag([energies[4]+energies[0],energies[0]+energies[4]])
            pre = expm(-1j*np.pi*(register+contact)/2)@initial
            np.testing.assert_allclose(abs(pre)**2,[0.5,0.5],atol=1e-13)
            rested = expm(-2j*(register+bias*target))@pre
            settings = []
            for analyzer_angle in (0,-np.pi/2):
                analyser = np.diag([1,np.exp(1j*analyzer_angle)])
                # A forward full-period complement gives the inverse splitter
                # on this native contact. Its common phase drops from both outputs.
                final = expm(-1.5j*np.pi*(register+contact))@analyser@rested
                p = float(abs(final[0])**2)
                analytic = float((1+np.cos(analyzer_angle-2*bias))/2)
                np.testing.assert_allclose(p,analytic,atol=1e-13)
                settings.append(analytic)
            outputs.append(settings)
        np.testing.assert_allclose(outputs[0],outputs[1],atol=1e-14)
        # An observer sees one shared click law for both absolute hypotheses.
        clicks = [int(rng.binomial(65536,np.clip(p,0,1))) for p in outputs[0]]
        cases.append({"target_detuning":bias,"clicks_per_65536":clicks,"click_law_by_energy_hypothesis":outputs})
    return {"fixture":chamber["fixture"],"native_donor_port":chamber["parked_reference"],
            "native_target_port":[chamber["chamber"],chamber["entry"]],
            "neutral_upper_gap_alternatives":[float(b["vacuum_referenced_stock_energies"][4]) for b in ledgers],
            "compared":cases,"dwell":2,"inputs_sha256":{f.name:sha256(f.read_bytes()).hexdigest()
                for f in (route_file,ledger_file)},"scope":"Neutral calibration copies on the original custody edge. The donor loses one weak constituent whenever the target gains one; all interference reads the energy difference between donor and target."}


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    data=json.dumps(run(),indent=2)+"\n"
    path=HERE/"donor.json"
    if args.write:
        path.write_text(data)
    else:
        assert path.read_text()==data
    print("Verified identical native donor laws for both absolute gaps and response to the detuning control.")
