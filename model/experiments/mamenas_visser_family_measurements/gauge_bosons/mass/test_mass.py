"""Independent finite ring, symmetry, receiver and held Standard Model comparisons."""
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.gauge_bosons.mass import __main__ as gauge

R = json.loads((Path(__file__).with_name("results.json")).read_bytes())


def test_spatial_operator_and_rest_form():
    # Direct discrete-space operators commute with translations; the Fourier blocks
    # must reproduce actual site-to-site amplitudes even when a neutral mass is lifted.
    size = 5
    step = np.roll(np.eye(size), -1, axis=0)-np.eye(size)
    for lift in (False, True):
        M, channels = gauge.source_map(.44, .17, lift)
        for name, (direction, _) in channels.items():
            m = np.linalg.norm(M @ direction)
            if name.startswith("photon") or name.startswith("g"):
                assert abs(m-(.17 if lift else 0)) < 1e-12
            elif name == "Z":
                assert abs(m-np.hypot(.44, .17)) < 1e-12
            else:
                assert abs(m-.44) < 1e-12
        v = channels["Z"][0]
        h = gauge.LENGTH/size
        B = np.vstack((gauge.LIGHT*step/h, np.hypot(.44, .17)*np.eye(size)))
        H = np.block([[np.zeros((size, size)), B.T],
                      [B, np.zeros((2*size, 2*size))]])
        actual = expm(-2j*H)[size//2, 0]
        samples = []
        for k in range(size):
            u = expm(-2j*gauge.hamiltonian(k, size, M, gauge.LIGHT))[:12, :12]
            samples.append(np.vdot(v, u@v))
        np.testing.assert_allclose(actual, np.fft.ifft(samples)[size//2], atol=1e-12)


def test_every_seam_same_two_rate_ratio():
    golden = (1+np.sqrt(5))/2
    for edge in law.LABELLING:
        gamma, delta = law.cell_seam_terms(edge)
        for s in (.3, .8, np.sqrt(2)):
            for bracket in (True, False):
                h = 1j*s*gamma + bracket*s*s*delta
                a = np.linalg.eigvalsh(h[:3,:3])[-1]
                b = np.linalg.eigvalsh(h[3:,3:])[-1]
                assert abs(b/a-golden**-2) < 2e-12


def test_conjugates_controls_and_all_held_banks():
    count = 0
    for lab in R["labs"]:
        for row in lab["rows"]:
            count += len(row["fits"])
            for name, f in row["fits"].items():
                assert f["rest_agrees"] and f["third_agrees"]
                _, lower, upper = f["speed_squared"]
                measured = row["channels"][name]["matched_and_orthogonal_pulse"]
                _, L = measured[1]["joint99"]
                if row["arm"] == "onsite":
                    assert lower <= 0 <= upper
                    assert measured[0]["yes"] == 0
                else:
                    assert lower <= .25 <= upper
                    assert measured[0]["joint99"][0] > L
                if name.startswith(("g", "photon")):
                    if row["arm"] == "lifted":
                        assert f["held_rest"][1] > .16
                    else:
                        assert f["held_rest"][2] < .000108
            if row["arm"] == "routed":
                anchored = row["Z_anchored_rest_GeV"]
                for sign in ("+", "-"):
                    assert anchored["W"+sign][1] > 85
                    assert anchored["W"+sign][2] < 85.4
            if row["arm"] != "onsite":
                assert row["fits"]["W+"]["effective_inertial_mass_hbar_one"][1] > 1.5
        colour = lab["internal_colour"]
        for axis in (0, 1):
            lo, hi = colour["native"][axis]["joint99"]
            assert lo <= .5 <= hi
        assert colour["supplied_g1"][0]["joint99"][0] > .999
        lo = colour["supplied_g1_then_g4"][2]["joint99"][0]
        hi = colour["supplied_g4_then_g1"][2]["joint99"][1]
        assert lo-hi > .249
    assert count == 208
    assert R["new_probability_banks"] == 1272



def test_geometric_colour_blocks_and_fixed_port_internal_crossing():
    from model.experiments.mamenas_visser_defect_catalogue.particle_search.colour_and_nucleons import pair_modes
    from model.candidate_laws.mamenas_visser.candidate import seam_kraus

    receipt = json.loads(Path(__file__).with_name("colour_witness.json").read_bytes())
    templates = {k:v.reshape(3, 3) for k,v in pair_modes().items()}
    symmetric = [templates[k] for k in receipt["real_symmetric_traceless"]]
    antisymmetric = [templates[k] for k in receipt["imaginary_antisymmetric"]]
    for edge in law.LABELLING:
        r = seam_kraus(edge, .7)[0][:3, :3]
        for form in symmetric:
            for foil in antisymmetric:
                assert abs(np.vdot(foil, r@form@r.T)) < 1e-12
    for lab in receipt["labs"]:
        readings = lab["readings"]
        assert readings["shared_native_only"]["joint99_interval"][1] < .00312
        assert readings["internal_SU3_pulse"]["joint99_interval"][0] > .99744
