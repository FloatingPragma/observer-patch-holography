"""The full three-position probe and native coincidence clock have independent failure modes."""
import json
from pathlib import Path

import numpy as np

from .coincidence import local_test
from .spectrum import independent_cube


def test_symmetry_lift_honors_odd_plane_and_outer_walls():
    assert max(independent_cube()) < 1e-12


def test_coincidence_uses_the_material_hand():
    assert max(local_test()['full_code_operator_errors']) < 1e-12
    assert max(local_test(True)['full_code_operator_errors']) > .5


def test_hydrogen_transition_and_absolute_binding_on_both_clocks():
    results = json.loads((Path(__file__).parent/'RESULTS.json').read_text())['boards']
    observed = 97492.2112/82258.9191
    for radius, board in results.items():
        assert all(bank['hits']+bank['boundary_exits'] == bank['starts'] for bank in board['source']['through_absorption'])
        assert all(bank['covered'] for bank in board['source']['through_absorption'])
        for name, r in board['exchanges'].items():
            energy = r['sectors']['odd_x']['energies']
            ground = r['sectors']['even']['energies'][0]
            np.testing.assert_allclose(r['ground_to_second_odd_over_first_odd'], (energy[1]-ground)/(energy[0]-ground))
            assert all(a > .1 for a in r['ground_to_odd_dipole_amplitudes_abs'][:2])
            assert all(st['covered'] for sec in r['sectors'].values() for mode in sec['two_station_work'] for st in mode['stations'])
            assert (abs(r['ground_to_second_odd_over_first_odd']/observed-1) < .05) == (name == 'sharp')
            assert (energy[1] < 0) == (name == 'sharp' and radius == '59')
