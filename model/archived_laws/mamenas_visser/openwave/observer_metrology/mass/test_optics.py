import gzip
from hashlib import sha256
import json

import numpy as np
import pytest

from . import optics as op
from . import __main__ as bench


def test_local_position_grating_reproduces_reflected_channel_with_both_momentum_signs():
    size = 64
    cells = np.arange(size)
    coin = np.diag(np.exp(1j * np.array([-0.23, 0.23])))
    plus = (np.eye(2) + op.SIGMA_X) / 2
    minus = np.eye(2) - plus
    blocks = op.MESH // 2
    eta = np.pi / (2 * blocks)
    for direction in (-1, 1):
        wind_in, wind_out = direction * 3, -direction * 2
        incoming = wind_in * op.SITES // size
        outgoing = abs(wind_out) * op.SITES // size
        probability = op.reflection(coin, incoming, [outgoing], 1)[0][0]
        wave = np.zeros((2, size, 2), complex)
        wave[0, :, 0] = 1 / np.sqrt(size)
        grating = np.exp(2j * np.pi * (wind_in - wind_out) * cells / size)[:, None]
        optical = np.exp(-4j * np.pi * np.array([abs(wind_in), abs(wind_out)]) / size)
        for _ in range(blocks):
            pre = wave @ coin.T
            moving = (
                np.roll(pre @ plus.T, 2, axis=1) + np.roll(pre @ minus.T, -2, axis=1)
            ) @ coin.T
            moving *= optical[:, None, None]
            right, left = moving
            wave = np.array(
                [
                    np.cos(eta) * right - 1j * np.sin(eta) * grating.conj() * left,
                    np.cos(eta) * left - 1j * np.sin(eta) * grating * right,
                ]
            )
        assert np.sum(abs(wave[1]) ** 2) == pytest.approx(probability, abs=1e-10)
        ft = np.fft.fft(wave, axis=1)
        assert np.argmax(np.sum(abs(ft[1]) ** 2, axis=1)) == (wind_in - wind_out) % size


def test_complete_primary_scans_constrain_the_actual_free_recoil_without_a_lineshape_fit():
    report = json.loads((bench.HERE / "results.json").read_bytes())
    raw = gzip.decompress((bench.HERE / "scans.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == report["scans_sha256_uncompressed"]
    banks = json.loads(raw)["labs"]
    excerpt = json.loads(bench.rest.sphere.EXCERPT.read_bytes())
    n_settings = 0
    for lab, scans in zip(report["labs"], banks, strict=True):
        for port, rows in lab["ports"].items():
            coin, _, _, _ = bench.read_material(excerpt, report["contrast"], int(port))
            rest_energy = -op.MESH * np.angle(coin[0, 0])
            for label, row in rows["optical"].items():
                stages = scans[port][label]
                for stage in stages:
                    for _, refused, through, reflected in stage:
                        assert min(refused, through, reflected) >= 0
                        assert refused + through + reflected == op.SHOTS
                    n_settings += len(stage)
                if label.startswith("cut"):
                    assert all(k[3] == 0 for stage in stages for k in stage)
                    continue
                incident = int(label.split("/")[1])
                final = stage[np.argmax([a[3] / (a[2] + a[3]) for a in stages[-1]])]
                assert final[0] == row["winning_magnitude"]
                p = (
                    abs(
                        row["signed_optical_rulers"]["incoming"]["winding"]
                        - row["signed_optical_rulers"]["outgoing"]["winding"]
                    )
                    * op.FREQUENCY_UNIT
                )
                assert p == row["recoil_momentum"]
                momentum = np.sign(incident) * p / op.MESH
                transfer = bench.rest.returning_wave(
                    coin, momentum, not label.startswith("parked")
                )
                freq = -np.angle(np.linalg.eigvals(transfer)) * op.MESH / 2
                expected = max(freq) - rest_energy
                low, high = row["energy_transfer"][1:]
                assert low <= expected <= high
                assert (
                    max(abs(freq))
                    + abs(rest_energy)
                    + 2 * abs(incident) * op.FREQUENCY_UNIT
                    < np.pi * op.MESH / 2
                )
                if row.get("finite_mass"):
                    assert (
                        row["finite_mass"][1]
                        <= max(rest_energy, 0)
                        <= row["finite_mass"][2]
                    )
                    assert np.min(freq) - rest_energy < low or np.min(freq) == np.max(
                        freq
                    )
            for _, f in rows["independent_standing"].items():
                assert (
                    f["chart_frequency"][1]
                    <= f["chart_frequency"][0]
                    <= f["chart_frequency"][2]
                )
    assert n_settings == 16650


def test_retarder_and_work_matched_controls_and_held_standard_model_comparison():
    report = json.loads((bench.HERE / "results.json").read_bytes())
    assert all(
        e["finite_consistent_with_standing"] for e in report["consensus"].values()
    )
    assert (
        report["mass_ratio_upper_any_two_sources"]
        < 2.41
        < min(report["PDG_charged_lepton_ratios"].values())
    )
    for lab in report["labs"]:
        four, ten = lab["ports"]["4"], lab["ports"]["10"]
        assert len(four["booked_services"]) == len(ten["booked_services"]) == 2
        base, shift = (
            four["independent_standing"][a]["chart_frequency"]
            for a in ("host", "retarder")
        )
        assert shift[1] - base[2] <= 3 / 16 <= shift[2] - base[1]
        for n in bench.INCIDENCES:
            first = four["optical"][f"moving/{n}"]
            changed = four["optical"][f"retarder/{n}"]
            assert max(first["finite_mass"][1], changed["finite_mass"][1]) <= min(
                first["finite_mass"][2], changed["finite_mass"][2]
            )
            assert (
                four["optical"][f"parked/{n}"]["energy_transfer"][1]
                <= 0
                <= four["optical"][f"parked/{n}"]["energy_transfer"][2]
            )
        zero = lab["ports"]["7"]["optical"]["zero_turn/65536"]
        assert zero["finite_mass"][1] == 0 and zero["finite_mass"][2] < 0.000231


def test_signed_ruler_and_contact_disturbance_on_adversarial_momenta():
    rng = np.random.default_rng(41)
    for n in (0, -1, 1, 777, -(2**22) - 11, 2**24 + 17):
        assert op.wavelength(n, 0.11, rng)["winding"] == n
    coin = np.diag(np.exp(1j * np.array([-0.011, 0.011])))
    n = np.arange(1991, 38000, 31)
    no_phase, eta = op.reflection(coin, 2**16, n, 128)
    shift, _ = op.reflection(coin, 2**16, n, 128, offset=0.1875)
    np.testing.assert_allclose(no_phase, shift, atol=2e-10)
    for k, pref in zip(n, no_phase, strict=True):
        q = (k + 2**16) * op.FREQUENCY_UNIT / op.MESH
        init = op.optical_step(2**16, 2) * coin[0, 0] ** 2
        final = op.optical_step(k, 2) * np.linalg.eigvals(
            bench.rest.returning_wave(coin, q, True)
        )
        assert (
            pref * np.min(abs(final - init)) ** 2 <= (4 * np.sin(eta / 2)) ** 2 + 2e-11
        )
