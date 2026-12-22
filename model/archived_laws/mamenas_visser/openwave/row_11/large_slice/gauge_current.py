"""Test the gauge paper's specified port current on enrolled Mamenas–Visser bookings."""

import argparse
from itertools import combinations
import json
from math import log, sqrt

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import rotations
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ...row_22.archive_colour_families import measure as accession
from ...row_22.lean_10m_evidence.collective_readout import recorded_owners
from ...row_29.lean_10m_evidence.shared_polarimeter import booked_words, port_frames
from .family_band_readout import HERE, certificate

exact = certificate.p566
RESULT = HERE / "gauge-current.json"
MODELS = ("native", "quadrupole", "paper")


def charges(axes, mode):
    if mode == "native":
        return np.zeros((12, 3, 3))
    quad = np.array([np.outer(v, v) / 2 - np.dot(v, v) * np.eye(3) / 6 for v in axes])
    return quad if mode == "quadrupole" else quad + np.eye(3) / 12


def current_ranks(axes, native_menus):
    # Bind the exact Q(sqrt(5)) vertices to the archived port order.
    vertices = exact.standard_vertices()

    def real(x):
        return float(x.a) + sqrt(5) * float(x.b)

    numeric = np.array([[real(x) for x in v] for v in vertices])
    order = np.argmin(np.linalg.norm(axes[:, None] - numeric[None, :], axis=2), axis=1)
    np.testing.assert_allclose(axes, numeric[order], atol=1e-14)
    if len(set(order)) != 12:
        raise ValueError("Port labels are not a bijection to the exact current frame")
    result = {}
    for mode in MODELS:
        blocks = []
        for port, i in enumerate(order):
            v = vertices[i]
            a = exact.hat(tuple(x / exact.F5(2) for x in v))
            b = exact.hat(tuple(x.conj() / exact.F5(2) for x in v))
            q = exact.rzeros(3, 3)
            for j, k in np.ndindex(3, 3):
                if mode != "native":
                    q[j][k] = v[j] * v[k] / exact.F5(2)
                    if j == k:
                        q[j][k] = q[j][k] - exact.dot(v, v) / exact.F5(6)
                        if mode == "paper":
                            q[j][k] = q[j][k] + exact.ONE / exact.F5(12)
            pair = (exact.to_cmat(a, q), exact.to_cmat(b))
            blocks.append(pair)
            for k, block in enumerate(pair):
                matrix = [[complex(real(z.re), real(z.im)) for z in line] for line in block]
                np.testing.assert_allclose(
                    matrix, native_menus[mode][port][3 * k : 3 * k + 3, 3 * k : 3 * k + 3], atol=1e-14
                )
        flat = [exact.flatten(pair) for pair in blocks]
        brackets = [
            exact.flatten([exact.commutator(x, y) for x, y in zip(blocks[p], blocks[q], strict=True)])
            for p, q in combinations(range(12), 2)
        ]
        rank, derived = exact.rank(flat), exact.rank(brackets)
        assert exact.rank(flat + brackets) == rank
        result[mode] = {"rank": rank, "commutator_rank": derived, "central_dimension": rank - derived}
    assert [result[m]["rank"] for m in MODELS] == [6, 11, 12]
    return result


def central_blindness(menus):
    # The scalar is experimentally invisible under every ordinary sector-pinched
    # service. Compare the two Kraus blocks up to their separate scalar phases.
    maximum = 0.0
    for p, q in np.ndindex(12, 12):
        terms = [law.seam_terms(menus[m][p], menus[m][q]) for m in ("quadrupole", "paper")]
        for n in range(9):
            c = sqrt(min(2, n / 2))
            a, b = (law.seam_unitary(t, c) for t in terms)
            phase = np.exp(-1j * law.THETA * c / 12)
            maximum = max(
                maximum, np.max(abs(b[:3, :3] - phase * a[:3, :3])), np.max(abs(b[3:, 3:] - a[3:, 3:]))
            )
    assert maximum < 1e-13
    return float(maximum)


def archive_test(menus, axes):
    sites = []
    native_rates, paper_rates, bits = [], [], []
    draw = sim.wide_draws(202)
    for owner in recorded_owners():
        archive = np.frombuffer(bytes.fromhex(owner["clicks_hex"]), dtype="<u2").reshape(1000, 2)
        for slot, (p, pair) in enumerate(owner["gateways"]):
            if owner["sector_word"] >> p & 1 or np.any(axes[pair[0]] + axes[pair[1]]):
                continue
            stocks = port_frames(owner, p)[:, :, 0]
            masks = booked_words(owner)[:, 30 + slot]
            counts = np.array([int(b).bit_count() for b in masks])
            other = law.seam_terms(menus["paper"][pair[0]], menus["paper"][pair[1]])
            charged = np.array([law.seam_unitary(other, sqrt(min(2, n / 2)))[:3, :3] for n in range(9)])
            after = (charged[counts] @ stocks[..., None])[..., 0]
            p0 = np.clip(1 - stocks[:, 0] ** 2, 0, 1)
            # On an antipodal seam the axial and transverse amplitudes acquire
            # a relative phase. The uniform shift cancels in this detector.
            norm_squared = axes[p] @ axes[p]
            axis = axes[p] / sqrt(norm_squared)
            axial_x = (stocks @ axis) * axis[0]
            transverse_x = stocks[:, 0] - axial_x
            phase = law.THETA * np.sqrt(np.minimum(2, counts / 2)) * norm_squared / 2
            change = 2 * axial_x * transverse_x * (1 - np.cos(phase))
            p1 = np.clip(p0 + change, 0, 1)
            np.testing.assert_allclose(p1, 1 - abs(after[:, 0]) ** 2, atol=1e-13, rtol=0)
            observed = (archive >> p) & 1
            offered = np.array(
                [
                    draw(t, sim.READER, 0, (int(owner["owner"]),), 24).reshape(2, 12)[:, p]
                    for t in range(1000)
                ]
            )
            np.testing.assert_array_equal(offered < p0[:, None], observed)
            native_rates.extend(p0[500:])
            paper_rates.extend(p1[500:])
            bits.extend(observed[500:])
            sites.append(
                {
                    "row": owner["reported_row"],
                    "port": p,
                    "ordered_pair": pair,
                    "checked_reader_bits": observed.size,
                    "held_forecast_rms_difference": round(
                        float(np.sqrt(np.mean((p1[500:] - p0[500:]) ** 2))), 9
                    ),
                }
            )
    p0, p1, y = map(np.array, (native_rates, paper_rates, bits))
    d = p1 - p0
    weight = float(d @ d)
    if weight == 0:
        raise ValueError("No held reading distinguishes the two forecasts")
    # All forecasts condition on the recorded preparations and bookings, which
    # never depend on the terminal reader draws. The two readers are held out.
    score = d @ (y - p0[:, None]) / weight
    radius = sqrt(log(2 * 2 / 0.01) / (2 * weight))
    groups = {}
    for name, take in (("lower", d < 0), ("unchanged", d == 0), ("higher", d > 0)):
        if np.any(take):
            groups[name] = {
                "bookings": int(take.sum()),
                "clicks_A_B": y[take].sum(axis=0).tolist(),
                "observed_click_fractions_A_B": np.round(y[take].mean(axis=0), 9).tolist(),
                "native_mean_click_probability": round(float(p0[take].mean()), 9),
                "paper_mean_click_probability": round(float(p1[take].mean()), 9),
            }
    return {
        "enrollment": sites,
        "held_dates_per_port": 500,
        "reader_bits_verified_all_dates": 2 * 1000 * len(sites),
        "held_observations_per_station": len(d),
        "prediction_difference_squared_sum": round(weight, 9),
        "held_by_direction_of_forecast_change": groups,
        "calibrated_forecast_amplitude_A_B": np.round(score, 9).tolist(),
        "simultaneous_99_half_width": round(radius, 9),
        "forecast_native": 0,
        "forecast_paper_insertion": 1,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    axes, second = law.port_vectors()
    assert law.PARAMETERS["port_charge"]["value"] == 0
    menus = {m: np.array(law.generators(axes, second, charges(axes, m))) for m in MODELS}
    np.testing.assert_array_equal(menus["native"], law.generators(axes, second))
    ranks = current_ranks(axes, menus)
    # Algebra-level covariance does not show that source histories enact all these paths.
    covariance = 0.0
    for g in rotations():
        perm = list(g)
        pairs = [np.linalg.lstsq(frame, frame[perm], rcond=None)[0].T for frame in (axes, second)]
        transform = np.zeros((6, 6))
        transform[:3, :3], transform[3:, 3:] = pairs
        for currents in menus.values():
            covariance = max(
                covariance, np.max(abs(transform @ currents @ transform.T - currents[perm]))
            )
    assert covariance < 1e-13
    run = json.loads(accession.RUN.read_bytes())["archive"]
    result = {
        "source": run["prefix"] + "/full.records.npz",
        "etag": run["objects"]["full.records.npz"]["etag"],
        "ranks": ranks,
        "brackets_checked_per_menu": 66,
        "port_rotation_identities_per_menu": 720,
        "ordinary_central_shift_checks": 12 * 12 * 9,
        "central_shift_maximum_residual": round(central_blindness(menus), 13),
        "records": archive_test(menus, axes),
    }
    if args.write:
        RESULT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif json.loads(RESULT.read_bytes()) != result:
        raise ValueError("Gauge-current test differs from its deposited result")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
