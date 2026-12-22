"""Complete-channel checks independent of the filtered and momentum readers."""
import gzip
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag

from model.executable_model import carrier
from ..row_02.acquisition import mode_frame
from . import instrument as inst
from .measure import effective, predict
from .momentum import deliver, wave_pairs

HERE = Path(__file__).parent


def test_registered_product_channel_on_a_three_site_optical_probe():
    axial, circ = (v[:3] for v in mode_frame(inst.EDGE, 0, inst.ACTIVE))
    ground = [circ.conj(), axial, circ]
    excited = [axial, circ, axial]
    combine = lambda registers: np.kron(np.kron(*registers[:2]), registers[2])
    vacuum = combine(ground)
    chart = np.stack([combine([excited[i] if i == site else g for i, g in enumerate(ground)])
                      for site in range(3)], axis=1)
    for factors in inst.ARMS.values():
        ops = inst.service(inst.ACTIVE, factors)
        local = ops[0][:3, :3]
        booked = np.kron(np.kron(local, local), np.eye(3))
        one = inst.optical_word(ops)
        for n in (1, 3):
            visit = np.linalg.matrix_power(booked, n)
            vacuum_phase = np.vdot(vacuum, visit @ vacuum)
            restricted = chart.conj().T @ visit @ chart/vacuum_phase
            np.testing.assert_allclose(restricted, np.diag([one[0]**n, one[1]**n, 1]), atol=2e-14)
            ket = np.array([1, 2j, -3])/math.sqrt(14)
            np.testing.assert_allclose(deliver(ket, one, n), restricted @ ket, atol=2e-14)


def test_cutoff_forecasts_match_the_finite_resolvent_for_a_distinct_receiver():
    size = 8
    phase = 0.73
    survival = 0.58
    width = 1/survival - 1
    word = np.diag([np.exp(1j*phase)]*2 + [1]*(size-2))
    resolvent = (1-survival)*np.linalg.inv(np.eye(size) - survival*word)
    sites = np.arange(size)
    vectors = np.exp(2j*math.pi*np.outer(sites, sites)/size)/math.sqrt(size)
    for p in (1, -1):
        for m in (1, 2, 3):
            modes = np.r_[np.arange(m+1), np.arange(size-m,size)]
            filt = vectors[:,modes] @ vectors[:,modes].conj().T
            cal, held = [], []
            for ports in ((0, 1), (size-1, 2)):
                launch = (np.eye(size)[ports[0]] + p*np.eye(size)[ports[1]])/math.sqrt(2)
                projected = filt @ launch
                admission = np.vdot(projected, projected).real
                sample = projected/math.sqrt(admission)
                return_read = np.vdot(sample, resolvent @ sample)
                target = cal if ports == (0, 1) else held
                target.extend([admission, sum(abs(sample[:2])**2), return_read])
            fit = effective(cal[2], 0, cal[0], width)
            forecast = predict(fit, cal[0], held[1], width)
            assert abs(forecast[0] - held[2]) < 1e-13
            d = np.expm1(1j*phase)
            assert abs(fit[0] - width*d/(width - (1-cal[0])*d)) < 1e-13


def test_native_momentum_channels_and_changed_exchange_against_dense_unitaries():
    size, phase, n = 12, 0.81, 3
    turns = np.full(2, np.exp(1j*phase))
    odd = np.array([1, -1])/math.sqrt(2)
    contact = np.outer(odd, odd)
    local = np.exp(1j*phase)*(np.eye(2) + np.expm1(0.5j*phase)*contact)
    changed = np.linalg.matrix_power(block_diag(local, np.eye(size-2)), n)
    for m in range(1,size//2):
        pairs = wave_pairs(size,m)
        for launch, receive in pairs.values():
            f = np.vdot(receive[:2], launch[:2])
            native = np.vdot(receive, deliver(launch, turns, n) - launch)
            np.testing.assert_allclose(native, f*np.expm1(1j*n*phase), atol=1e-14)
            np.testing.assert_allclose(deliver(launch, turns, n, split=True), changed @ launch, atol=1e-14)
        assert abs(np.vdot(pairs["even"][0], pairs["odd"][0])) < 1e-14
    s, h = wave_pairs(size,3)["reverse"]
    assert abs(np.vdot(h[:2], s[:2])) < 1e-14


def test_registered_routes_raw_bank_totals_and_held_controls():
    base = json.loads(gzip.decompress((HERE/"counts.json.gz").read_bytes()))
    scan = json.loads(gzip.decompress((HERE/"momentum_counts.json.gz").read_bytes()))
    boards = [carrier.cell(), *(carrier.federation(i) for i in range(3))]
    for graph, size in zip(boards,(6,29,64,128), strict=True):
        cycle = inst.circuit(graph)
        assert len(cycle) == len(set(cycle)) == size
        assert all(b in graph.neighbours[a] for a, b in zip(cycle, (*cycle[1:],cycle[0]), strict=True))
    for lab in base:
        for s in lab["odd_precision"]["scans"]:
            counts = [b for b in s["rows"] if "calibration_blocks" in b]
            assert all(sum(r["calibration"]["xy"][0]) == inst.SHOTS*r["calibration_blocks"] for r in counts)
            assert s["summary"]["matched_compatible"] == s["summary"]["bare_compatible"] == 64
    for lab in scan:
        for b in lab["boards"]:
            for r in b["records"]:
                for arm in ("native", "changed_split"):
                    if arm in r:
                        assert all(sum(x) == inst.SHOTS for x in r[arm]["returned"])
                if not (0.5 <= r["kR_99"][0] <= r["kR_99"][1] <= 2):
                    continue
                c = r["native"]["coefficient"]
                if c["status"] == "measurable":
                    assert c["fixed_phase_compatible"] and c["fractional_change_99"][1] < 0.02
                if r["process"] == "odd":
                    assert r["changed_split"]["coefficient"]["fractional_change_99"][0] > 0.10
