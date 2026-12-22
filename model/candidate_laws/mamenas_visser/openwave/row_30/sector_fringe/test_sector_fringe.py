"""Independent native branch, rational clock-cut, and count-level checks."""

from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_30.sector_fringe import source
from model.executable_model.carrier import CELL_SEAMS, federation

HERE = Path(__file__).parent


def test_native_six_level_material_and_every_discovery_record():
    eye = np.eye(6)
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    rails = np.column_stack((np.kron(eye[3], eye[0]), np.kron(eye[0], eye[3])))
    later = law.seam_kraus((0, 5), np.sqrt(2))[1]
    # This terminal material polarizer has a nonzero imaginary off-diagonal.
    polarizer = (eye[3] + 1j * eye[4]) / np.sqrt(2)
    for aa, bb, s in product((1, -1), repeat=3):
        rotation = law.seam_kraus((0, 1), np.sqrt(np.clip(aa + bb - 2*s, 0, 2)))
        for target in (0, 1):
            commit = np.kron(rotation[1-target], rotation[target])
            native = commit @ ((np.eye(36) + s*swap)/2) @ rails
            changed = commit @ ((np.eye(36) + 1j*s*swap)/2) @ rails
            assert np.linalg.matrix_rank(native, tol=1e-12) == 1
            later_readings = []
            for phi in (0, np.pi/2, np.pi, -np.pi/2):
                released = np.array([1, np.exp(1j*phi)]) / np.sqrt(2)
                returned = native @ released
                expected = (1+s*np.cos(phi))/4
                np.testing.assert_allclose(np.vdot(returned, returned), expected, atol=8e-15)
                altered = changed @ released
                np.testing.assert_allclose(np.vdot(altered, altered), (1+s*(2*target-1)*np.sin(phi))/4,
                                           atol=8e-15)
                # Unnormalized post-discovery output weights every successful later read.
                if abs(np.sin(phi)) > .9:
                    later_readings.append(np.linalg.norm(polarizer.conj() @ later @ returned.reshape(6, 6))**2)
            assert abs(later_readings[0] - later_readings[1]) < 1e-14
            np.testing.assert_allclose(native[:, 1], s*native[:, 0], atol=7e-15)


def test_independent_exact_tag_trajectories_on_all_native_boards():
    for level in range(3):
        board = federation(level)
        # Only this independent path enumerator uses Fraction and sparse distributions.
        local = [[(12*c+a, 12*c+b) for c in range(board.cells)] for a,b in CELL_SEAMS]
        groupings = local + [board.external]*4 + list(reversed(local)) + [board.external]*4
        _, owners, _, kernels = source.transport(level)
        for j in (0, len(owners)-1):
            position = {12*owners[j]: Fraction(1)}
            for t, edges in enumerate(groupings, 1):
                for a, b in edges:
                    if a in position or b in position:
                        position[a] = position[b] = (position.get(a,0) + position.get(b,0))/2
                if t in kernels:
                    integers, denominator = kernels[t]
                    assert sum(position.values()) == 1
                    assert all(Fraction(v, denominator) == position.get(i, 0)
                               for i, v in enumerate(integers[:, j]))


def test_co_serviced_two_arm_receiver_on_a_complete_register():
    # Use three owners so that the phase of a known receiving displacement is complex.
    n = 3
    phase = np.exp(2j*np.pi/n)
    rail = np.array([1,1j])/np.sqrt(2)
    standing = np.tile(rail,n)/np.sqrt(n)
    moving = np.kron(phase**np.arange(n),rail)/np.sqrt(n)
    live0 = np.kron([1,0],standing)
    live1 = np.kron([0,1],moving)
    joint = (live0+live1)/np.sqrt(2)
    for displacement in (0,1):
        material = flag_only = 0j
        for j, sign, r in product(range(n), (1,-1), (0,1)):
            gate = np.zeros((2*n,2*n),complex)
            destination = (j+displacement)%n
            gate[2*destination+r,2*j:2*j+2] = np.array([1,sign])/2
            v = np.kron(np.eye(2),gate) @ joint
            # Direct bras and kets on both complete registers.
            material += 2*np.vdot(live1,v)*np.vdot(v,live0)
            branches = v.reshape(2,2*n)
            flag_only += 2*np.vdot(branches[0],branches[1])*phase**(-destination)
        assert abs(material-phase**(-displacement)/(2*n)) < 1e-14
        assert abs(flag_only-phase**(-displacement)) < 1e-14


def test_all_cartesian_receipts_and_positive_frames():
    r = json.loads((HERE / "results.json").read_bytes())
    shots, delta = r["shots"], r["simultaneous_signed_radius_99"]

    def xy(reading, expected):
        for k, value in zip(("X", "Y"), (expected.real, expected.imag), strict=True):
            positive, negative, outside = reading[k]
            assert positive+negative+outside == shots
            assert abs((positive-negative)/shots - value) <= delta

    for lab in r["labs"].values():
        hand = lab["clock_radians_99"]
        assert hand["0"][0] <= 0 <= hand["0"][1]
        assert max(hand["1"][0], hand["2"][0]/2) <= min(hand["1"][1], hand["2"][1]/2)
        for level, (cells, board) in enumerate(lab["boards"].items()):
            n = len(board["owners"])
            _, _, rails, kernels = source.transport(level)
            for t, c in board["localized_sector"].items():
                assert len(c) == 12*int(cells) and sum(c) == shots
            for quarter, bins in board["discoveries"].items():
                phi = int(quarter)*np.pi/2
                for name, counts in bins.items():
                    assert len(counts) == 16 and sum(counts) == shots
                    weights = list(product((0,1),(0,1),(1,-1),(0,1)))
                    sign = sum(w[2]*v for w,v in zip(weights,counts))/shots
                    handed = sum(w[2]*(2*w[3]-1)*v for w,v in zip(weights,counts))/shots
                    assert abs(sign - (np.cos(phi) if name == "native" else 0)) < delta
                    assert abs(handed - (np.sin(phi) if name != "native" else 0)) < delta
            for winding, mode in board["winding"].items():
                q = 2*np.pi*int(winding)/n
                xy(mode["source_neighbor_XY"], np.exp(1j*q))
                for label, bank in mode["stops"].items():
                    t = source.CUTS[label]
                    xy(bank["coherent_idle"], 1.)
                    xy(bank["coherent_translation"], np.exp(-1j*t*q))
                    if t == 0:
                        xy(bank["joint"], 1.)
                        continue
                    # Sum physical initial and terminal address pairs directly.
                    a, d = kernels[t]
                    public = sum(int(a[site,j])*np.exp(1j*q*(j-k))/(n*d) for k, pair in
                                 enumerate(rails) for site in pair for j in range(n))
                    xy(bank["flag_first_owner"], 1.)
                    xy(bank["flag_current_owner"], public)
                    xy(bank["joint"], public/(2*n))
                    assert abs(public) <= 1+1e-13
                for data in mode["tests"].values():
                    assert data["all_real_frequencies_gap_lower"] > 0
                    assert all(lo <= 0 <= hi for k in ("translation_recurrence_XY_99","idle_recurrence_XY_99")
                               for lo, hi in data[k])
