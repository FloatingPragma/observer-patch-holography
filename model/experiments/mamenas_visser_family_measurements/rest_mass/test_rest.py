"""Regression checks for the two independent rest-mass instruments and their controls."""

import json
from pathlib import Path
import numpy as np
import pytest

from . import __main__ as assay
from ..nucleons import sphere


def data():
    return json.loads(Path(assay.HERE / "results.json").read_bytes())


@pytest.mark.parametrize("q", [0.008, 0.2, 0.56])
def test_finite_inversion_for_both_curvatures_and_zero_turn(q):
    for g in (0.0, 0.009, 0.47, np.pi / 4 - 0.012, np.pi / 4, 0.91, 1.45):
        coin = np.diag(np.exp(1j * np.array([-g, g])))
        phase = -np.angle(assay.eigen_return(coin, q, 2, True)) / 2
        assert assay.finite_gap(q, phase - g) == pytest.approx(g, abs=3e-10)


def test_offset_cancels_and_exact_zero_momentum_includes_axial_host():
    excerpt = json.loads(sphere.EXCERPT.read_bytes())
    for port in assay.source_ports(excerpt):
        sector = sphere.first_word(excerpt)[port]
        service, _ = assay.material(sphere.steps(excerpt), port, sector, np.sqrt(2.0))
        host, circular, coin = assay.modes(service)
        H = np.vdot(host, service @ host)
        P = np.vdot(circular[:, 0], service @ circular[:, 0])
        shifted = np.exp(0.47j) * service
        np.testing.assert_allclose(
            np.conj(P) * H,
            np.conj(np.vdot(circular[:, 0], shifted @ circular[:, 0]))
            * np.vdot(host, shifted @ host),
            atol=1e-12,
        )
        for q in (0.0, 0.3):
            lifted = assay.returning_wave(np.exp(0.17j) * coin, q, True)
            np.testing.assert_allclose(
                lifted, np.exp(0.34j) * assay.returning_wave(coin, q, True)
            )


def test_two_stations_refinement_nulls_and_fixed_work():
    ds = data()
    assert (
        ds["targets"] == [1, 2, 4]
        and ds["matched_ports"] == [10]
        and ds["zero_turn_port"] == 7
    )
    for run in ds["runs"]:
        for bits, lab in zip(ds["clock_bits"], run["labs"], strict=True):
            assert sum(bits[: lab["clock_opportunities"]]) == lab["accepted_ticks"]
            assert (
                lab["pulse"]["speed"] == 1 and lab["onsite_only"]["pulse"]["speed"] == 0
            )
            assert lab["onsite_only"]["recoil"]["finite_rest_mass"] is None
            assert lab["zero_turn_routed"]["finite_interval"][0] == 0
            assert lab["zero_turn_routed"]["finite_interval"][1] < 0.00030
            for record in lab["ports"].values():
                phase = record["stationary"]["energy"]
                assert (
                    sum(record["selection"]["counts_axial_circular_plus_minus"])
                    == assay.SHOTS
                )
                assert (
                    record["one_cycle"]["energy_interval"][0]
                    <= phase
                    <= record["one_cycle"]["energy_interval"][1]
                )
                for kick in record["moving"]:
                    lo, hi = kick["finite_interval"]
                    assert lo <= phase <= hi
                    if run["mesh"] == 64:
                        lo, hi = kick["relativistic_interval"]
                        assert lo <= phase <= hi
            a, b = [lab["ports"][p] for p in ("4", "10")]
            assert len(a["active_edges"]) == len(b["active_edges"]) == 2
            assert (
                a["stationary"]["energy_interval"][1]
                < b["stationary"]["energy_interval"][0]
            )
    original = ds["runs"][0]["labs"][0]["ports"]["1"]["moving"][0]
    assert original["energy_interval"][1] < 0 and original["relativistic_mass"] is None


def test_position_space_release_and_single_anchor():
    ds = data()
    excerpt = json.loads(sphere.EXCERPT.read_bytes())
    tape = sphere.steps(excerpt)
    sector = sphere.first_word(excerpt)
    mesh = 16
    size = mesh * assay.LENGTH
    winding = 3
    q = 2 * np.pi * winding / size
    service, _ = assay.material(
        tape, 4, sector[4], ds["bookings"][str(mesh)]["contrast"]
    )
    coin = assay.modes(service)[2]
    eig, vec = np.linalg.eig(assay.returning_wave(coin, q, True))
    spin = vec[:, np.argmin(np.angle(eig))]
    wave = np.exp(1j * q * np.arange(size))[:, None] * spin / np.sqrt(size)
    landed = assay.guide.trace_flight(wave, coin, 2 * mesh, True)
    assert np.vdot(wave, landed) == pytest.approx(
        assay.eigen_return(coin, q, 2 * mesh, True), abs=2e-12
    )
    for k, lab in enumerate(ds["runs"][-1]["labs"]):
        anchor = lab["ports"]["1"]["moving"][0]["finite_rest_mass"]
        for run in ds["runs"]:
            for row in run["labs"][k]["ports"].values():
                for kick, converted in zip(
                    row["moving"], row["calibrated"], strict=True
                ):
                    assert converted["mass_MeV_c2"] == pytest.approx(
                        assay.ANCHOR_MEV * kick["finite_rest_mass"] / anchor
                    )
    for p in ds["ports"]:
        eps = 2**0.5 / 4096
        u, _ = assay.material(tape, p, sector[p], eps)
        measured = 4096 * assay.Rotation.from_matrix(u.real).magnitude()
        assert measured == pytest.approx(
            ds["ideal_limit_chart_masses"][str(p)], abs=0.00012
        )
