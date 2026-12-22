"""Count-only checks of both coincidence instruments and their original-start denominators."""
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta

HERE = Path(__file__).parent


def band(k,n):
    t = .01/4096
    return np.array([0 if k==0 else beta.ppf(t,k,n-k+1),1 if k==n else beta.isf(t,k+1,n-k)])


def test_complete_chains_and_calibration():
    doc=json.loads((HERE/"counts.json").read_bytes())
    n=doc["starts"]
    terminal,middle,_=doc["role_order"]
    for lab in doc["stations"]:
        for arm in ("preparation_calibration","inverse","forward"):
            prep=lab[arm]
            assert sum(prep["family_outcomes"])==n
            paths=np.array(prep["angular_then_address_transfers"])
            assert paths.sum()==prep["family_outcomes"][6+middle]
            assert paths[:,1,:,1].sum()==prep["ready"]
        fwd,inv=lab["forward"],lab["inverse"]
        joint=np.array(fwd["receiver_by_source_outcome"])
        stages=np.array(fwd["source"])
        assert stages.sum()==fwd["ready"]
        np.testing.assert_array_equal(joint.sum(axis=(-3,-2,-1)),stages)
        assert np.array(inv["emitter"]).sum()==inv["ready"]
        back=np.array(inv["receiver_by_source_sign"])
        np.testing.assert_array_equal(back.sum(axis=(1,2,3)),np.array(inv["emitter"])[:,1,2])
        cprep=band(lab["preparation_calibration"]["ready"],n)
        source=band(np.array(lab["source_calibration"])[:,1,2].sum(),n)
        cal=lab["calibrations"]
        upper=np.array(cal["(1, 5)"]["upper"])
        lower=np.array(cal["(1, 5)"]["lower"])
        # Conjugation exchanges the two circular lines on the outgoing neutral
        # reader. The charged tag alone has the same response for both inputs.
        assert np.max(np.abs(upper.sum(axis=1)-lower.sum(axis=1)))/n < .001
        assert np.max(np.abs(upper-lower[:,[2,1,0,3],:]))/n < .001
        assert np.array(lab["controls"]["cut"])[:,:,terminal].sum()==0
        for reader in (back,stages,joint):
            assert not reader[...,3].any() and not reader[...,3,:].any()
        for key,hits,forecast in (
            ("terminal_upper_terminal",joint[:,2,terminal,:,:,terminal].sum(),
             cprep*band(np.array(cal["(1, 5)"]["axial"])[:,2,terminal].sum(),n)*
             band(np.array(cal["(1, 7)"]["upper"])[:,:,terminal].sum(),n)),
            ("neutral_to_terminal",back[:,:,:,terminal].sum(),
             cprep*source*band(upper[:,:,terminal].sum(),n))):
            result=lab["results"][key]
            assert hits==result["count"]
            np.testing.assert_allclose(forecast,result["prediction"])
            observed=band(hits,n)
            assert max(forecast[0],observed[0]) <= min(forecast[1],observed[1])


def test_formed_target_charge_exchange_and_line_response():
    doc=json.loads((HERE/"formed_counts.json").read_bytes())
    for rows in doc["stations"]:
        assert len({tuple(row["origin"]) for row in rows})==18
        for row in rows:
            actual=np.array(row["charge_and_line_by_source_sign"])
            np.testing.assert_array_equal(actual.sum(axis=(1,2)),np.array(row["source"])[:,1,2])
            for table in [actual.sum(axis=0),*map(np.array,row["calibrations"])]:
                k=table[:,3:].sum()
                lo,hi=band(k,table.sum())
                assert lo < .5 < hi


def test_single_contact_held_daughter_counts():
    doc = json.loads((HERE / "single_contact_counts.json").read_text())
    n = doc["shots"]
    # Difference of two independent n-trial frequencies, simultaneous 99%.
    comparisons = 2 * 18 * 7 * 7
    tolerance = np.sqrt(np.log(2 * comparisons / .01) / n)
    for station in doc["stations"]:
        assert len({tuple(row["origin"]) for row in station}) == 18
        for row in station:
            axial, upper = np.asarray(row["counts"])
            assert axial.shape == upper.shape == (7, 7)
            assert (axial.sum(axis=1) == n).all() and (upper.sum(axis=1) == n).all()
            assert np.max(np.abs(axial - upper)) / n < tolerance


def test_coherent_arrival_from_independent_overlap():
    doc = json.loads((HERE / "coherent_arrival.json").read_text())
    plus = doc["words"].index([1, 1, 1])
    minus = doc["words"].index([1, 1, -1])
    active = doc["words"].index([1, -1, -1])
    receiver = doc["ports"].index(0)
    assert len({tuple(row["origin"]) for row in doc["rows"]}) == 18
    line_shifts = []
    for row in doc["rows"]:
        for mode, overlap in (("axial", 1), ("upper", 0)):
            arms = row["outcomes"][mode]
            coherent = np.asarray(arms["coherent"])[:, receiver]
            flagged = np.asarray(arms["flag_before_final"])[:, receiver]
            tracked = np.asarray(arms["flag_each_contact"])[:, receiver]
            np.testing.assert_allclose(np.asarray(arms["posted_service"])[:, receiver], 0)
            np.testing.assert_allclose(tracked, flagged, atol=1e-12, rtol=0)
            np.testing.assert_allclose(coherent.sum(), 3/8, atol=1e-12, rtol=0)
            np.testing.assert_allclose(flagged.sum(), 3/8, atol=1e-12, rtol=0)
            np.testing.assert_allclose(coherent[[plus, minus]].sum(axis=1),
                                       [(5 + 4*overlap)/64, 1/64], atol=1e-12, rtol=0)
            np.testing.assert_allclose(flagged[[plus, minus]].sum(axis=1),
                                       (3 + 2*overlap)/64, atol=1e-12, rtol=0)
            axial_line = doc["line_order"].index("axial")
            shift = (coherent[active, axial_line] / coherent[active].sum()
                     - flagged[active, axial_line] / flagged[active].sum())
            if mode == "upper":
                line_shifts.append(shift)
            else:
                assert abs(shift) < 1e-12
    assert min(line_shifts) < -.04 and max(line_shifts) > .07


def test_held_release_joins_source_and_charge_counts():
    doc = json.loads(gzip.decompress((HERE / "held_release.json.gz").read_bytes()))
    starts = doc["starts_per_station_arm_donor"]
    assert [(d["origin"]["level"], d["origin"].get("sweep")) for d in doc["donors"]] == [
        (13, None)
    ] * 9 + [(202, 48), (202, 1000)]
    rates = {
        "emitted": {"retained": 5 / 128, "route_recorded": 3 / 128, "posted_service": 0},
        "host": {"retained": 9 / 128, "route_recorded": 5 / 128, "posted_service": 0},
    }
    for donor in doc["donors"]:
        for lab in donor["stations"]:
            assert sum(lab["parent_charged_line_counts"]) == starts
            for source, arms in lab["controls"].items():
                admitted_line = 2 if source == "emitted" else 1
                for arm, panel in arms.items():
                    source_counts = np.array(panel["source_sign_parent_and_collector_line_counts"])
                    admitted = np.array(panel["admitted_by_source_sign"])
                    assert source_counts.sum() == starts
                    assert sum(row[-1] for row in panel["joint_counts"]) == admitted.sum()
                    if source == "emitted":
                        np.testing.assert_array_equal(admitted, source_counts[:, 1, admitted_line])
                    else:
                        assert np.all(admitted <= source_counts[:, 1, admitted_line])
                    for sign, word, flag, location, marked, clear_a, clear_b, count in panel["joint_counts"]:
                        assert count > 0 and all(0 <= v < 3 for v in (location, marked, clear_a, clear_b))
                        assert 0 <= word < 8 and (flag < 3 if arm == "route_recorded" else flag == 3)
                        if arm == "posted_service":
                            assert location == 0
                        if word == 0 and location == 2:
                            assert (clear_a == 2) + (clear_b == 2) == int(source == "emitted")
                    plus = sum(r[-1] for r in panel["joint_counts"] if r[1] == 0 and r[3] == 2)
                    assert plus == panel["events"]["charge_arrival_plus_word"]
                    lower, upper = band(plus, starts)
                    assert lower <= rates[source][arm] <= upper
