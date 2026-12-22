"""Weigh the same declared spherical source by an interior area deficit and exterior clocks."""
from __future__ import annotations

import argparse
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import least_squares
from scipy.spatial import ConvexHull
from scipy.stats import beta

from model.candidate_laws.interval_echo_published_records.spherical_dust.experiment import measured_frame
from model.candidate_laws.mamenas_visser.candidate import port_vectors
from model.executable_model.carrier import cell
from .archive import HERE, ROOT, SNAPSHOT

FILE = HERE / "results.json"
DUST = ROOT / "model/candidate_laws/interval_echo_published_records/spherical_dust"
NATIVE_IE = DUST / ("source_population/coverage/release/confirmed_visits/extended_sources/"
                    "ordinary_passage/common_geometry/clock_and_range/loaded_endpoint/exterior_field/analysis.json")
SEAM = tuple(cell().seams)
A, B = np.array(SEAM).T
FACES = {tuple(x) for x in cell().faces()}
FREE = np.ones((12, 3), dtype=bool)
FREE[0, :] = False
FREE[1, 1:] = False
FREE[5, 2] = False


def read(file):
    return json.loads(Path(file).read_text())


def z_mass(z, inner=2., outer=4.):
    if not 0 < inner < outer or z <= 0 or z**2 >= outer / inner:
        raise ValueError("Stationary spherical clock inversion has no finite admissible solution")
    return (1 - z**2) / (2 * (1 / inner - z**2 / outer))


def native_ie_control():
    rec = read(NATIVE_IE)
    return {"relative_material_flux_for_one_ordinary": rec["lensing"]["ordinary_source_flux"],
            "extra_flux_per_enclosed_rerouting": rec["lensing"]["extra_flux_per_enclosed_rerouting"],
            "source_clock_error": rec["source_clock_error"], "source": str(NATIVE_IE.relative_to(ROOT))}


def dust():
    record = read(DUST / "results.json")
    clocks = read(DUST / "exterior_reader.json")
    interior = {}
    for arm, surveys in record["ball_surveys"].items():
        sizes = {}
        for panel in surveys:
            n = panel["inverse_radius"]
            rows = []
            for obs in panel["observers"]:
                gamma = float(measured_frame(obs["frame_phase_stamps"], n)[0])
                mu = -5 * obs["area_over_r4"] / (8 * pi * gamma**2)
                rows.append({"frame": obs["frame"], "clock_gamma": gamma, "area_over_l4": obs["area_over_r4"],
                             "area_mass_length": mu, "volume_stop_error": obs["volume_stop_error"]})
            sizes[str(n)] = rows
        interior[arm] = sizes
    exterior = {}
    inner, outer = clocks["areal_radii"]
    for arm, obs in clocks["readouts"].items():
        emitted = obs["emitted_inner_ticks"]
        received = obs["received_outer_ticks"]
        n, m = emitted[1] - emitted[0], received[1] - received[0]
        z = n / m
        # Four rounded time stamps can change either duration by at most one whole tick.
        zl, zh = (n - 1) / (m + 1), (n + 1) / (m - 1)
        exterior[arm] = {"inner_duration_ticks": n, "outer_duration_ticks": m, "z": z,
                         "mass_length": z_mass(z, inner, outer),
                         "stamp_rounding_interval": [z_mass(zh, inner, outer), z_mass(zl, inner, outer)],
                         "free_release_mass_length": obs["mu_from_two_release_intervals"]}
    mass_count = record["masses"]["ordinary"][0]
    gain = exterior["ordinary"]["mass_length"] / mass_count
    first = interior["ordinary"]["512"][0]["area_mass_length"]
    return {"area_source": str((DUST / "results.json").relative_to(ROOT)),
            "clock_source": str((DUST / "exterior_reader.json").relative_to(ROOT)),
            "exterior_radii": [inner, outer], "ordinary_posted_count": mass_count,
            "exterior_gain_per_ordinary_count": gain, "area_calibration_at_coarsest_rest": first / mass_count,
            "active_count_from_held_clock": exterior["held"]["mass_length"] / gain,
            "active_count_from_held_area_after_coarse_ordinary_calibration":
                interior["held"]["8192"][0]["area_mass_length"] * mass_count / first,
            "interior_area_inversions": interior, "exterior_clock_inversions": exterior}


def native_clocks(data):
    n = data["trains_per_gate"]
    # The reference experiment bounds train-count variance uniformly over its calibrated rate rectangle.
    if data["allowed_rate_rectangle"] != [.2, .4]:
        raise ValueError("The archived variance bound uses the calibrated rectangle [0.2, 0.4]")
    rows = []
    for arm in data["arms"]:
        estimates = {}
        for route in arm["routes"]:
            first, last = route["gates"]
            length = last["sender_ticks"] - first["sender_ticks"]
            rate = (last["total_receiver_ticks"] - first["total_receiver_ticks"]) / (n * length)
            variance_max = 6 * (last["sender_ticks"] + first["sender_ticks"]) + 4 * .8 * 1.8
            error = sqrt(variance_max / (n * (.01 / 8))) / length
            estimates[route["direction"]] = (rate, rate - error, rate + error)
        # On the declared identification A=inner, the proper frequency ratio is A/B.
        # The reciprocal experiment with B sending reads A ticks per B tick directly.
        z, lo, hi = estimates["B to A"]
        spin = arm["port_banks"]
        intrinsic = [b["independent_spin_hits"] / (b["bookings"] * b["spin_click_given_tick"]) for b in spin]
        # Allocate half of a new 1% budget to the eight gate ratios and half to the eight
        # independent spin banks before dividing out intrinsic hand response.
        intervals = []
        for b in spin:
            yes, nspin = b["independent_spin_hits"], b["bookings"]
            q = .005 / (2 * 8)
            ci = np.array([beta.ppf(q, yes, nspin - yes + 1), beta.isf(q, yes + 1, nspin - yes)])
            intervals.append(ci / b["spin_click_given_tick"])
        h_ratio = intrinsic[0] / intrinsic[1]
        h_bounds = [intervals[0][0] / intervals[1][1], intervals[0][1] / intervals[1][0]]
        rows.append({"source_z_probability": arm["source_z_probability"], "hand": arm["hand"],
                     "A_over_B_rate": z, "A_over_B_interval": [lo, hi], "reciprocal_route_A_over_B": 1/estimates["A to B"][0],
                     "intrinsic_spin_A_over_B": h_ratio, "corrected_rate": z / h_ratio,
                     "corrected_rate_interval": [(z - sqrt(2)*(z - lo)) / h_bounds[1],
                                                 (z + sqrt(2)*(hi - z)) / h_bounds[0]],
                     "applying_spherical_radii_2_4": z_mass(z),
                     "hypothetical_mass_length_interval": [z_mass(hi), z_mass(lo)]})
    return rows


def initial_embedding():
    coords = port_vectors()[0] / 2
    shift = coords - coords[0]
    ex = shift[1] / np.linalg.norm(shift[1])
    ey = shift[5] - np.dot(shift[5], ex) * ex
    ey /= np.linalg.norm(ey)
    return shift @ np.array([ex, ey, np.cross(ex, ey)]).T


def embedding(lengths):
    """Embed the measured lengths on the star-shaped Euclidean branch reached from the usual cell."""
    start = initial_embedding()

    def xyz(parameters):
        coords = np.zeros((12, 3))
        coords[FREE] = parameters
        return coords

    def residual(parameters):
        coords = xyz(parameters)
        return np.linalg.norm(coords[A] - coords[B], axis=1) - lengths

    def jacobian(parameters):
        coords = xyz(parameters)
        gradients = coords[A] - coords[B]
        gradients /= np.linalg.norm(gradients, axis=1)[:, None]
        result = np.zeros((30, 12, 3))
        result[np.arange(30), A] = gradients
        result[np.arange(30), B] = -gradients
        return result[:, FREE]

    fit = least_squares(residual, start[FREE], jac=jacobian, gtol=1e-14, ftol=1e-14, xtol=1e-14)
    coords = xyz(fit.x)
    hull = ConvexHull(coords)
    faces = {tuple(sorted(triangle)) for triangle in hull.simplices}
    xyz0, xyz1 = start - start.mean(axis=0), coords - coords.mean(axis=0)
    area = volume = solid_angle = 0.
    for tri in sorted(FACES):
        row = list(tri)
        if np.linalg.det(xyz0[row]) < 0:
            row[1], row[2] = row[2], row[1]
        a, b, c = xyz1[row]
        det = np.linalg.det(xyz1[row])
        if det <= 0:
            raise ValueError("The native faces fail the prescribed outward angular orientation")
        la, lb, lc = np.linalg.norm(xyz1[row], axis=1)
        denominator = la*lb*lc + np.dot(a,b)*lc + np.dot(b,c)*la + np.dot(c,a)*lb
        solid_angle += 2 * np.arctan2(det, denominator)
        volume += det / 6
        area += np.linalg.norm(np.cross(b-a, c-a)) / 2
    if np.max(abs(fit.fun)) > 1e-10 or abs(solid_angle - 4*pi) > 1e-10:
        raise ValueError("The fitted native triangles do not enclose the prescribed radial filling")
    return {"volume": float(volume), "area": float(area), "vertices": coords.tolist(),
            "hull_volume": float(hull.volume), "hull_face_set_matches": faces == FACES,
            "solid_angle": float(solid_angle),
            "maximum_edge_residual": float(np.max(abs(fit.fun))),
            "rigidity_sigma_min": float(np.linalg.svd(fit.jac, compute_uv=False)[-1])}


def reconstructed_volumes(cells):
    bins = cells["source_chambers"]
    names = ["-0.125", "0.125"]

    def extract(chamber):
        return [chamber[f"{i}-{j}"] for i, j in SEAM]

    sets = [extract(bins[tag]) for tag in names]
    lengths = [np.array([x["ticks"] / (2 * x["trials"]) for x in group]) for group in sets]
    intervals = [np.array([x["distance_interval"] for x in group]) for group in sets]
    true = [np.array([x["exact_distance"] for x in group]) for group in sets]
    if not np.array_equal(true[0], true[1]):
        raise ValueError("The archived source arms do not share their exact link laws")
    a, b = map(embedding, lengths)
    # All edge intervals hold jointly in the original survey. Only a homologous
    # dilation changes every length by the same ratio and the volume by its cube.
    lo = max(intervals[1][:, 0] / intervals[0][:, 1])
    hi = min(intervals[1][:, 1] / intervals[0][:, 0])
    if lo > hi:
        raise ValueError("The calibration excludes a single common dilation")
    cap = cells["probe_change_link_2_3"]
    control_l = lengths[1].copy()
    control_l[SEAM.index((2, 3))] = cap["ticks"] / (2 * cap["trials"])
    # Exact conditional randomization under identical per-edge mark rates. Conditional on the
    # pooled failure count for the two equal-size negative-binomial banks, its split is beta-binomial.
    pooled = (lengths[0] + lengths[1]) / 2
    delta = 1e-5
    gradient = []
    for j in range(len(SEAM)):
        step = np.zeros(30)
        step[j] = delta
        gradient.append((embedding(pooled + step)["volume"] - embedding(pooled - step)["volume"]) / (2 * delta))
    weights = np.array(gradient)
    rng = np.random.default_rng(834101)
    n = np.array([x["trials"] for x in sets[0]])
    if not np.array_equal(n, [x["trials"] for x in sets[1]]):
        raise ValueError("The paired volume randomization requires equal bank sizes")
    total = np.array([x["ticks"] + y["ticks"] for x, y in zip(*sets, strict=True)])
    draws = 8191
    split = rng.binomial(total, rng.beta(2*n, 2*n, size=(draws, len(SEAM))))
    null = ((2 * split - total) / (2*n)) @ weights
    observed = float((lengths[1] - lengths[0]) @ weights)
    p = (1 + int(np.count_nonzero(abs(null) >= abs(observed)))) / (draws + 1)
    # A smooth interior-only positive metric factor keeps every measured boundary distance
    # and boundary clock fixed on this very fitted chamber. The ball lies in its star kernel.
    relative = np.array(b["vertices"]) - np.mean(b["vertices"], axis=0)
    distances = []
    for triplet in FACES:
        u, v1, w = relative[list(triplet)]
        normal = np.cross(v1-u, w-u)
        distances.append(abs(np.dot(u, normal)) / np.linalg.norm(normal))
    radius = min(distances) / 2
    completions = []
    for amp in (-1., 0., 1.):
        dv, err = quad(lambda y: 4*pi*radius**3 * y**2 * np.expm1(3*amp*(1-y*y)**4),
                       0., 1., epsabs=1e-13)
        completions.append({"amplitude": amp, "proper_volume": b["volume"] + dv,
                            "boundary_area": b["area"], "numerical_error_of_volume_change": err})
    return {"geometry": "Star-shaped Euclidean interior with the registered 20 flat faces, fitted from the regular-cell initial embedding",
            "observed": dict(zip(names, (a, b), strict=True)), "observed_volume_difference": b["volume"] - a["volume"],
            "common_mean_length_volume": embedding(true[0])["volume"], "exact_source_volume_difference": 0.,
            "common_dilation_ratio_confidence_interval": [float(lo), float(hi)],
            "homologous_volume_ratio_interval": [float(lo**3), float(hi**3)],
            "conditional_randomization": {"draws": draws, "seed": 834101,
                "statistic": "differential of triangulated volume at pooled link means, positive chamber minus negative chamber",
                "observed": observed, "two_sided_p": p},
            "hybrid_probe_substitution_volume": embedding(control_l)["volume"],
            "probe_read_23": control_l[SEAM.index((2, 3))],
            "native_reference_read_23": lengths[1][SEAM.index((2, 3))],
            "same_measured_polyhedron_interior_metric": {"interior_support_radius": radius,
                                                          "completions": completions},
            "source_entropy_slopes": cells["source_entropy_slopes"]}


def run():
    inputs = read(SNAPSHOT)
    if inputs["screen_conformal_control"]["ricci_scalar"] != "-12*a":
        raise ValueError("Conformal completion requires the pinned screen convention")
    counter = []
    for a in (-1., 0., 1.):
        volume, error = quad(lambda r: 4*pi*r*r*np.exp(3*a*(r*r-1)**2/4), 0., 1.,
                             epsabs=1e-13, epsrel=1e-13)
        counter.append({"a": a, "boundary_lapse": 1., "boundary_area": 4*pi, "bulk_proper_volume": volume,
                        "integration_error": error, "boundary_Ricci_scalar": -12*a})
    return {"schema": "oph.native_gravity.indirect_mass.v1", "native_MV_source_sha256": inputs["raw_sha256"],
            "published_interval_echo_dust": dust(), "native_interval_echo_flux_control": native_ie_control(),
            "native_MV_clock_material_comparison": native_clocks(inputs["clock"]),
            "native_MV_euclidean_radar_volume": reconstructed_volumes(inputs["cell"]),
            "conformal_completions_of_same_screen": counter}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    g = parser.add_mutually_exclusive_group(required=True)
    g.add_argument("--write", action="store_true")
    g.add_argument("--check", action="store_true")
    args = parser.parse_args()
    receipt = run()
    if args.write:
        FILE.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    else:
        from numpy.testing import assert_allclose

        def compare(a, b):
            if isinstance(a, dict):
                if a.keys() != b.keys():
                    raise ValueError("Different receipt keys")
                for k in a:
                    compare(a[k], b[k])
            elif isinstance(a, list):
                for x, y in zip(a, b, strict=True):
                    compare(x, y)
            elif isinstance(a, (float, int)):
                assert_allclose(a, b, rtol=1e-10, atol=1e-12)
            elif a != b:
                raise ValueError("Receipt metadata changed")
        compare(receipt, read(FILE))
        print("Gravity mass receipt reproduced")


if __name__ == "__main__":
    main()
