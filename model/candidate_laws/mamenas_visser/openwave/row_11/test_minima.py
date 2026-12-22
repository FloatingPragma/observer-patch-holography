"""Independent finite Fourier projector and positive-band census."""
import json
from pathlib import Path

import numpy as np

from .__main__ import fourier_power


def test_deferred_meter_against_a_full_controlled_projector():
    length = 15
    a = np.array([1,1j,2-1j],complex)
    a /= np.linalg.norm(a)
    P = np.outer(a,a.conj())
    u = np.exp(.71j)
    U = np.eye(3) + (u-1)*P
    for j in range(3):
        input_vector = np.eye(3)[:,j]
        histories = np.array([np.linalg.matrix_power(U,n)@input_vector for n in range(length)])
        full = abs(np.fft.fft(histories,axis=0)/length)**2
        prediction = (1-abs(a[j])**2)*fourier_power(1.,length,unitary=True)
        prediction += abs(a[j])**2*fourier_power(u,length,unitary=True)
        np.testing.assert_allclose(prediction,full.sum(axis=1),atol=1e-14)
        accepted = np.array([np.diag(U)[j]**n for n in range(length)])
        expected = abs(np.fft.fft(accepted)/length)**2
        np.testing.assert_allclose(fourier_power(U[j,j],length),expected,atol=1e-14)
        np.testing.assert_allclose(sum(expected),sum(abs(accepted)**2)/length,atol=1e-15)


def test_three_exact_positive_minima_and_all_start_sources():
    record = json.loads(Path(__file__).with_name("results.json").read_bytes())
    for lab in record["labs"]:
        for case in lab["cases"].values():
            assert case["roles"] == [1,2,0]
            bands=case["bands"]
            assert len(bands)==3
            for first,second in zip(bands,bands[1:]):
                assert first["standing_per_tick_99"][1] < second["standing_per_tick_99"][0]
            for band in bands:
                assert band["kinetic_coefficient_99"][0] > .999
                assert band["all_mode_trace_max_error"] < 5e-14
                g = np.mean(band["standing_per_tick_99"])
                q = np.arange(-band["spatial_modes"]//2+1,band["spatial_modes"]//2+1)*np.pi/band["spatial_modes"]
                # Diagonalize the literal measured coin–translation–coin word.
                coin = np.diag([np.exp(-1j*g),np.exp(1j*g)])
                X = np.array([[0,1],[1,0]])
                shift = np.cos(2*q)[:,None,None]*np.eye(2)-1j*np.sin(2*q)[:,None,None]*X
                phase = np.abs(np.angle(np.linalg.eigvals(coin@shift@coin)))[:,0]/2
                assert np.argmin(phase) == np.nonzero(q==0)[0][0]
                assert all(sum(x["counts"])==record["shots"] for x in band["held"].values())
            if "one_frequency_read" in case:
                reader=case["one_frequency_read"]
                for arm in reader["observed"].values():
                    assert all(sum(bank)==record["shots"] for bank in arm["three_tag_bins_then_refusal"])
                assert reader["observed"]["deferred"]["correct_per_start_99"][0] < reader["deferred_best_possible_upper"]
                assert reader["observed"]["every_turn"]["correct_per_start_99"][0] > reader["deferred_best_possible_upper"]+.1
