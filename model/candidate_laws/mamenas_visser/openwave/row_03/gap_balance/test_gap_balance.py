"""Re-score the public sign/label tapes and independently reconstruct the decisive operators."""
import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate
from model.experiments.mamenas_visser_family_measurements.rest_mass import __main__ as rest

HERE = Path(__file__).resolve().parent


def observations():
    return json.loads((HERE / "records.json").read_bytes())


def check_bank(bank, initial):
    totals = np.asarray(bank["terminal_counts"])
    probs = np.asarray(bank["conditional_probabilities"])
    prefix = np.asarray(bank["input_tuple_counts"]).reshape((3,) * len(initial))
    assert prefix.sum() == 2**26
    assert prefix[initial] == totals.sum() == bank["accepted"]
    assert abs(probs.sum() - 1) < 2e-12
    assert totals[probs == 0].sum() == 0
    indices = np.asarray(bank["first_terminal_trials"])
    assert np.all(totals.ravel() >= np.bincount(indices, minlength=totals.size))
    return totals, probs


def test_all_input_and_sign_readers_and_heralded_inventory():
    for lab in observations()["labs"]:
        for port in lab["ports"].values():
            counts, _ = check_bank(port["identical_axial"], (0, 0))
            assert counts.sum() == counts[0, 0, 0]
            record = port["helpers"]
            counts, probabilities = check_bank(record["bank"], (0, 1, 0, 2))
            assert np.count_nonzero(probabilities) == 16
            for i, j, t, h, v, k in np.argwhere(probabilities > 0):
                assert sorted((t, h)) == [0, 1] and sorted((v, k)) == [0, 2]
                assert probabilities[i, j, t, h, v, k] == 1/16
            assert counts[:, :, 1, :, 2, :].sum() == counts[:, :, 1, 0, 2, 0].sum() == record["conversion"]
            lo, hi = record["both_positive_fraction_99"]
            assert lo < 1/16 < hi
            for a in port["supplied_bookings"].values():
                check_bank(a, (0, 0))
            for a in port["singlet_readers"].values():
                check_bank(a["bank"], (0, 0))
                for b in a["local_basis_banks"]:
                    check_bank(b, (0, 0))


def test_all_driven_seams_with_real_rodrigues_and_the_unfiltered_return():
    excerpt = json.loads(rest.sphere.EXCERPT.read_bytes())
    tape = rest.sphere.steps(excerpt)
    optical = json.loads((HERE.parents[1] / "observer_metrology/mass/results.json").read_bytes())
    atlas = candidate.port_vectors()
    for lab in observations()["labs"]:
        for port, data in lab["ports"].items():
            site = int(port)
            sector = rest.sphere.first_word(excerpt)[site]
            weak = rest.material(tape, site, sector, optical["contrast"])[0]
            axis = Rotation.from_matrix(weak.real).as_rotvec()
            gap = 64 * np.linalg.norm(axis)
            axis /= np.linalg.norm(axis)
            assert abs(gap - data["principal_gap"]) < 1e-10
            assert data["upper_optical_interval"][0] < gap < data["upper_optical_interval"][1]
            raw = rest.material(tape, site, sector, math.sqrt(2))[0].real[:, 0]
            axial_weight = float((axis @ raw)**2)
            np.testing.assert_allclose(data["raw_axial_upper_cold"],
                                       [axial_weight, (1-axial_weight)/2, (1-axial_weight)/2], atol=5e-13)
            assert len(data["supplied_bookings"]) == 10
            for key, evidence in data["supplied_bookings"].items():
                left, right = [int(i) for i in key.split("-")]
                x, y = atlas[sector][[left, right]]
                rotvec = -candidate.THETA*(math.sqrt(2)*(x+y)/4 + np.cross(x,y)/4)
                c = float(axis @ Rotation.from_rotvec(rotvec).apply(axis))
                local = np.array([c*c, (1-c*c)/2, (1-c*c)/2])
                probs = np.asarray(evidence["conditional_probabilities"])
                np.testing.assert_allclose(probs[1], np.outer(local, local)/2, atol=1e-13)
                assert probs[0, 0, 0] == 1/2
                assert evidence["double_upper_fraction_99"][0] > 0
                assert abs(probs[1, 1, 2] + probs[1, 2, 1] - 2*probs[1, 1, 1]) < 1e-12


def test_supplied_pointer_levels_and_existing_four_basis_reader():
    for lab in observations()["labs"]:
        for port in lab["ports"].values():
            marginals = []
            for name, rec in port["singlet_readers"].items():
                work = 1 if name == "principal" else 2
                counts, probs = check_bank(rec["bank"], (0, 0))
                want = np.zeros((2, 3, 3, 3))
                want[:, 0, 0, 1] = [1/9, 4/9]
                want[:, 1, 2, work] = want[:, 2, 1, work] = [1/9, 1/9]
                np.testing.assert_allclose(probs, want, atol=1e-13)
                marginals.append(probs.sum(axis=-1))
                assert counts[:, 1, 2, work].sum() + counts[:, 2, 1, work].sum() == sum(rec["opposite_by_pointer"])
                bases = [np.array(b["conditional_probabilities"])[0] for b in rec["local_basis_banks"]]
                fidelity = (sum(np.trace(b)/b.sum() for b in bases)-1)/3
                expected = 1 if name == "principal" else 5/9
                assert abs(fidelity - expected) < 1e-12
                lo, hi = rec["conditional_positive_sign_fidelity_99"]
                assert lo <= expected <= hi
            np.testing.assert_array_equal(*marginals)


def test_compensated_reader_on_all_boundary_inputs_and_wrong_pointer_mutation():
    # Rebuild by grouping material and work levels by exact integer total energy.
    # An arbitrary independent phase probes orientation insensitivity of this argument.
    singlet = np.zeros(9, complex)
    singlet[[0, 5, 7]] = [1, np.exp(.83j), np.exp(.83j)]
    target = np.outer(singlet, singlet.conj())/3
    g, tick = 2, 21
    for lifted in (False, True):
        one = np.array([g, 2*g, 0]) + np.array([tick, tick, 0])*lifted
        material = np.add.outer(one, one).ravel()
        energy = (material[:, None] + tick*np.arange(3)).ravel()
        dephased_target = target * (material[:, None] == material[None, :])
        assert abs(np.linalg.eigvalsh(dephased_target)[-1] - (2/3 if lifted else 1)) < 1e-14
        # In the lifted case the bare spin-zero effect has an energy-changing matrix element.
        bare_change = (material[:, None]-material[None, :])*target
        assert abs(abs(bare_change[0, 5]) - (tick/3 if lifted else 0)) < 1e-14
        coherent = np.tile(singlet[:, None], (1,3)).ravel()
        project = np.zeros((27, 27), complex)
        for value in set(energy.tolist()):
            vector = np.where(energy == value, coherent, 0)
            if abs(np.vdot(vector, vector)-3) < 1e-11:
                project += np.outer(vector, vector.conj())/3
        np.testing.assert_allclose(project @ project, project, atol=1e-14)
        np.testing.assert_allclose((energy[:, None]-energy[None, :])*project, 0, atol=1e-14)
        assert abs(np.trace(project) - (2 if lifted else 3)) < 1e-14
        assert abs(abs(project[3*5+(2 if lifted else 1), 1]) - 1/3) < 1e-14
        complement = np.eye(27) - project
        np.testing.assert_allclose(project.conj().T @ project + complement.conj().T @ complement,
                                   np.eye(27), atol=1e-14)


def test_optical_pointer_from_raw_phase_translation_and_click_counts():
    auxiliary = json.loads((HERE/"optical-pointer.json").read_bytes())
    rung = observations()["pointer_rung_chart_units"]
    copies = auxiliary["quanta_per_rung"]
    assert math.isclose(copies*math.pi/2, rung)
    for lab in auxiliary["labs"]:
        for label, events in lab["modes"].items():
            mode = int(label)
            residue = 0
            for b, (distance, prior, refused, plus, minus) in enumerate(events["position"]["translation_counts"]):
                assert distance == 2**(25-b) and prior == residue and refused+plus+minus == 2**20
                if minus > plus:
                    residue += 2**b
            assert residue-(2**26 if residue >= 2**25 else 0) == mode
            phases = []
            for exposure in ("short", "long"):
                xy = events["time"][exposure]["counts_refused_positive_negative_XY"]
                assert all(r+x+y == 2**28 for r,x,y in xy)
                z = complex(*[(x-y)/(x+y) for _,x,y in xy])
                phases.append(np.angle(z))
            winding = round((16*phases[0]-phases[1])/math.tau)
            observed = (phases[1]+math.tau*winding)/16
            lo, hi = events["photon_energy_interval"]
            assert lo <= observed <= hi and lo < (math.pi/2 if mode else 0) < hi
            assert events["rung_interval"] == [copies*lo, copies*hi]
        monitor = lab["pointer"]
        bright = monitor["filled_clicks"]/monitor["calibration_cells_per_arm"]
        dark = monitor["blank_clicks"]/monitor["calibration_cells_per_arm"]
        assert 0 < dark < 0.01 and .70 < bright < .80
        for tag, reads in monitor["rung_clicks"].items():
            for observed in reads:
                # Independent inversion of the background-subtracted detector response.
                n = round((observed-dark*monitor["total_cells_per_read"])/((bright-dark)*copies))
                assert n == int(tag)
