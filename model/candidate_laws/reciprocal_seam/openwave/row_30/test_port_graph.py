"""Verify the sphere reconstruction with all physical ports and two different boundary conditions."""

import numpy as np
from scipy.linalg import eigvalsh

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_30 import port_graph as sphere


def test_all_960_physical_source_columns_at_a_complex_frequency():
    arrays, _ = sphere.sphere_records()
    internal = sphere.port_board().internal_edges
    for enrollment in (True, False):
        gates = sphere.sphere_gateways(arrays, enrollment)
        physical = sphere.physical_generator(80, internal, gates)
        frequency = 42.375 + 0.375j
        reconstruction = sphere.SphereResolvent(80, internal, gates, frequency)
        for start in range(0, 960, 48):
            sources = np.zeros((960, 48))
            sources[start:start+48] = np.eye(48)
            response = reconstruction.solve(sources)
            np.testing.assert_allclose(physical @ response - frequency * response, sources, atol=3e-13, rtol=0)


def test_spectral_counts_against_full_physical_sphere_and_congruent_control():
    archive, _ = sphere.sphere_records()
    internal = sphere.port_board().internal_edges
    data = sphere.report()
    assert matches(sphere.OUT, data)
    spectra = []
    for wired, record in zip((True, False), data["records"], strict=True):
        gates = sphere.sphere_gateways(archive, wired)
        full = eigvalsh(sphere.physical_generator(80, internal, gates).toarray())
        spectra.append(full)
        for energy, predicted in record["states_below_exchange_energy"]:
            assert np.min(abs(full - energy)) > 1e-6
            assert np.count_nonzero(full < energy) == predicted

    # One group of mouths per owner is deliberately rerouted to the same
    # three non-adjacent ports. The native peer identities and slot order stay fixed.
    slot = {(i, int(port)): k for i, row in enumerate(archive["mouths"]) for k, port in enumerate(row)}
    equilateral = (0, 2, 8)
    foil = [(i, equilateral[slot[i, p]], j, equilateral[slot[j, q]]) for i,p,j,q in gates]
    realized = eigvalsh(sphere.physical_generator(80, internal, foil).toarray())
    forecast = sphere.congruent_spectrum(80, gates)
    np.testing.assert_allclose(realized, forecast, atol=1e-10, rtol=0)
    assert list(map(lambda x: np.count_nonzero(x < 40.57), [forecast, spectra[1], spectra[0]])) == [0, 24, 44]


def test_held_arrivals_on_both_sources_and_wirings():
    data = sphere.report()
    normal, rebooked = (entry["held_loads"] for entry in data["records"])
    for bank in (*normal, *rebooked):
        p = bank["scalar_forecast_probability"]
        error = bank["forecast_error_upper"]
        assert abs(bank["direct_port_probability"] - p) <= error
        assert abs(bank["arrived"] / bank["issued"] - p) <= error + bank["simultaneous_99_sampling_radius"]
    assert normal[1]["source_owner_port"] == rebooked[1]["source_owner_port"] == [2,3]
    assert normal[1]["arrived"] == 0 and normal[1]["direct_port_probability"] > 0
    assert rebooked[1]["arrived"] / rebooked[1]["issued"] > .67
