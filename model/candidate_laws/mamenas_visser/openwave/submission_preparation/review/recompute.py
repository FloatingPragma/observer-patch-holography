"""Review from the original recorded counts. No experiment or packet module is imported."""

import gzip
import hashlib
import json
import math
import statistics
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.stats import beta

HERE = Path(__file__).resolve().parent
RER = HERE.parents[5]
STUDY = HERE.parents[1] / "gravity_geometry"
SIGNAL = STUDY / "native_signal"


def load(file):
    return json.loads(file.read_text())


def point_in_band(point, band):
    if not band[0] <= point <= band[1]:
        raise ValueError(f"{point} falls outside {band}")


def calibrated_interval(successes, total, family):
    tail = 0.01 / (2 * family)
    return (
        0.0
        if successes == 0
        else float(beta.ppf(tail, successes, total - successes + 1)),
        1.0
        if successes == total
        else float(beta.ppf(1 - tail, successes + 1, total - successes)),
    )


def product_interval(a, b):
    corners = [x * y for x, y in product(a, b)]
    return min(corners), max(corners)


def local_and_sky():
    local = load(SIGNAL / "cap-meter.json")
    ref, cold, hot = np.array(local["reference_and_held_joint_counts"])
    assert ref.sum() == hot.sum() == cold.sum() == 2**26 and ref[2, 1] == 0
    residual = math.log(int(ref[1, 0]) / int(ref[2, 0]))
    charge = residual * (hot[2].sum() - cold[2].sum()) / hot.sum()
    point_in_band(charge, (0.05770186825, 0.05770186827))
    ref_word, matched_word, hot_m, cold_m = (
        calibrated_interval(k, 2**26, 4)
        for k in (ref[1, 0], ref[2, 0], hot[2].sum(), cold[2].sum())
    )
    log_interval = [
        math.log(ref_word[0] / matched_word[1]),
        math.log(ref_word[1] / matched_word[0]),
    ]
    charge_band = product_interval(
        log_interval, [hot_m[0] - cold_m[1], hot_m[1] - cold_m[0]]
    )
    assert charge_band[0] > 0
    # Change just the matched-pair comparison from deterministic to fair. The
    # action on this pair is zero for either sign in both source mixtures.
    wrong_law = {}
    conditional_scores = {"native": [], "fair": []}
    for transfer in [Fraction(-1, 24), Fraction(1, 24)]:
        weights = [
            Fraction(n, 9) + sign * transfer
            for n, sign in zip([4, 2, 2, 1], [1, -1, -1, 1])
        ]
        comparator = []
        for active in (0, Fraction(1, 2)):
            bins = {v: Fraction(0) for v in [-1, 0, 1]}
            score = 0.0
            for weight, action, booked in zip(
                weights,
                [-1, 0, 0, 1],
                [Fraction(1, 2), Fraction(1, 2), active, Fraction(1, 2)],
            ):
                bins[action] += weight * booked
                bins[0] += weight * (1 - booked)
                # Subtract the fair ordinary sign score. Equal spectra on the
                # single ports cancel the energy terms between the two arms.
                score -= float(weight) * sum(
                    float(q) * math.log(2 * float(q)) for q in (booked, 1 - booked) if q
                )
            conditional_scores["fair" if active else "native"].append(score)
            comparator.append(bins)
        assert comparator[0] == comparator[1]
        wrong_law[str(transfer)] = [str(n) for n in comparator[0].values()]
    changed_charge = {name: x[1] - x[0] for name, x in conditional_scores.items()}
    assert (
        abs(changed_charge["native"] - math.log(2) / 12) < 1e-14
        and changed_charge["fair"] == 0
    )
    # A shared resting density alone leaves the trace of pressure free. The
    # static weak-field source is rho + p1 + p2 + p3 in c=1 units.
    active = [1 + sum(p) for p in ((0, 0, 0), (-1, -1, -1))]
    assert active == [1, -2]
    # Different assignments of the same two shell masses have the same total.
    # For 1 < r < 2 their enclosed source and radial acceleration differ.
    shell_masses = ((1, 3), (3, 1))
    shell_force = [-s[0] / 1.5**2 for s in shell_masses]
    assert (
        sum(shell_masses[0]) == sum(shell_masses[1])
        and shell_force[0] != shell_force[1]
    )
    room = load(SIGNAL / "local_calibrations.json")["rooms"][0]
    dest = room["receiver"]
    assert room["geometry"][room["source"]][dest] == 12
    hits = []
    medians = []
    with np.load(SIGNAL / "local_calibrations.npz") as data:
        for mode in range(4, 10):
            history = data[f"calibrated_cap_{mode}"]
            times = history[:, 2 + dest]
            assert np.all((times > 0) & (times <= 257))
            hits.append(int(np.count_nonzero(times <= 256)))
            if mode >= 8:
                medians.append(float(np.median(times[times <= 256])))
    assert hits == [512, 512, 0, 512, 3029, 3331] and medians == [43, 43]

    # SPARC ReadMe gives fixed-width catalogue fields. Rotation files have ten columns.
    cat = RER / "code/cosmology/rar_deep_regime/data"
    rings = {}
    for line in (cat / "table2.dat").read_text().splitlines():
        name, _, r, v, dv, gas, disk, bulge, *_ = line.split()
        rings.setdefault(name, []).append(
            tuple(map(float, (r, v, dv, gas, disk, bulge)))
        )
    arms = [[], []]
    pairs = []
    for line in (cat / "table1.dat").read_text().splitlines():
        cols = line.split()
        name = cols[0]
        inc, lum, scale, gas = (float(cols[i]) for i in (5, 7, 11, 13))
        quality = int(cols[17])
        sequence = sorted(rings[name])
        if (
            quality > 2
            or inc < 30
            or min(lum, scale) <= 0
            or any(abs(r[5]) > 0 for r in sequence)
        ):
            continue

        def baryon(r):
            return r[3] * abs(r[3]) + 0.5 * r[4] * abs(r[4])

        def eligible(r):
            return (
                r[0] >= 4 * scale
                and 0 < baryon(r) / r[0] * 1e6 / 3.0856775814913673e19 <= 1.2e-11
            )

        outer = sequence[-1]
        if not eligible(outer):
            continue
        group = hashlib.sha256(name.encode("ascii")).digest()[0] % 2
        mass = 0.5 * lum + 1.33 * gas
        arms[group].append((outer[1], baryon(outer), mass))
        inner = next(
            (r for r in sequence if r[0] <= 0.8 * outer[0] and eligible(r)), None
        )
        if group == 0 and inner is not None:
            excess = inner[1] ** 2 - baryon(inner)
            if excess >= 0:
                pairs.append(
                    [
                        abs(math.sqrt(baryon(outer) + excess * scale_factor) - outer[1])
                        for scale_factor in (1, inner[0] / outer[0])
                    ]
                )
    test, train = arms
    assert (len(train), len(test), len(pairs)) == (35, 39, 19)
    errors = []
    for exponent in (1, 0.5):
        gain = statistics.median((v * v - b) / m**exponent for v, b, m in train)
        errors.append(
            statistics.median(
                abs(v - math.sqrt(b + gain * m**exponent)) for v, b, m in test
            )
        )
    assert [round(x, 2) for x in errors] == [22.06, 7.48]
    paired_errors = np.median(pairs, axis=0).tolist()
    assert [round(x, 2) for x in paired_errors] == [6.53, 24.01]

    # Only the intersection counts below use supplied lens envelope endpoints.
    stacks = load(
        STUDY / "row19_overlap/astronomical_identification/matched-lensing.json"
    )
    intersections = {}
    for population, bins in stacks.items():
        flags = []
        for row in bins:
            lo, hi = row["linear_bounds"]["quadrature"]["kms"]
            lower, upper = row["observation_band"]
            flags.append(max(lo, lower) <= min(hi, upper))
        intersections[population] = sum(flags)
    assert intersections == {"All": 2, "LTG": 4}
    return dict(
        local_charge_nats=float(charge),
        local_charge_independent_99=charge_band,
        action_probabilities_native_and_fair=wrong_law,
        collar_under_same_action_controls=changed_charge,
        active_sources_for_same_density=active,
        middle_radius_accelerations_for_same_total=shell_force,
        theory_nats=math.log(2) / 12,
        remote_counts=hits,
        arrival_medians=medians,
        training=len(train),
        held=len(test),
        speed_medians=errors,
        two_radius_pairs=len(pairs),
        two_radius_speed_medians=paired_errors,
        lens_band_intersections=intersections,
    )


def entropy_and_stress():
    directory = STUDY / "row26_stationarity/interior_balance"
    bundle = load(directory / "bulk-pulses.json")
    ordinary = np.array(bundle["spectral_reference_counts"])
    k = -np.log(ordinary / ordinary.sum())
    histories = bundle["archive"]["ordinary_lines"]
    norm = 0.0
    for port in histories:
        for line in port:
            word = line["orthogonal_native_histories"]
            gain = sum(word[1::2]) / sum(word)
            norm += k[line["line"]] / gain
    with np.load(directory / "word-counts.npz") as data:
        freq = []
        for arm in ("lo", "hi"):
            counts = data["port_4_opposite_admixtures_" + arm]
            freq.append(int(counts[1::2].sum()) / int(counts.sum()))
    weak = 16 * norm * (freq[0] - freq[1])
    point_in_band(weak, (0.25598593, 0.25598596))

    # A constant band price cancels. A common price on the other two bands would
    # force the three source responses to have rank at most two.
    joint = load(directory / "spectral-stress.json")
    refs = np.array(joint["ordinary_label_counts"])
    trial_count = joint["trials_per_bank"]
    k = -np.log(refs / refs.sum())
    matrix = []
    boxes = []
    # Simultaneous Hoeffding coverage for 60 energy-band probabilities, 36 held
    # material label probabilities and six ordinary-reference frequencies.
    radius = math.sqrt(math.log(2 * 102 / 0.01) / (2 * trial_count))
    k_bounds = list(
        zip(-np.log(refs / refs.sum() + radius), -np.log(refs / refs.sum() - radius))
    )
    for s in joint["sources"]:
        arms = []
        for arm in s["arms"]:
            weights = [
                sum(
                    sum(
                        n
                        for n, b in zip(measure["counts"], measure["band"])
                        if b == band
                    )
                    for measure in arm["energy"]
                )
                for band in (2, 1)
            ]
            arms.append(
                np.array([*weights, np.dot(k, arm["label_counts"])]) / trial_count
            )
        matrix.append((arms[1] - arms[0]) * 16)
        band_radius = 16 * 2 * len(s["arms"][0]["energy"]) * radius
        boxes.extend(
            [(value - band_radius, value + band_radius) for value in matrix[-1][:2]]
        )
        lo, hi = (np.array(arm["label_counts"]) / trial_count for arm in s["arms"])
        parts = [
            product_interval(
                (higher - lower - 2 * radius, higher - lower + 2 * radius), score
            )
            for lower, higher, score in zip(lo, hi, k_bounds)
        ]
        boxes.append((16 * sum(a for a, b in parts), 16 * sum(b for a, b in parts)))
    determinant = float(np.linalg.det(matrix))
    point_in_band(determinant, (-0.05710820, -0.05710817))
    # The determinant is affine in each entry separately. Its extrema over this
    # simultaneous confidence rectangle occur at a corner.
    dets = [
        np.linalg.det(np.array(entries).reshape(3, 3)) for entries in product(*boxes)
    ]
    det_band = [min(dets), max(dets)]
    assert det_band[0] < determinant < det_band[1] < 0
    return dict(
        weak_full_cell_modular_secant=weak,
        cal_normalization=norm,
        three_source_determinant=determinant,
        determinant_independent_99=det_band,
    )


def independent_probe():
    endpoints = {}
    with np.load(SIGNAL / "independent-probe.npz") as data:
        assert sum(len(raw) for raw in data.values()) == 24576
        for column, label in ((2, "first_internal"), (3, "first_polarimeter")):
            gains = []
            boxes = []
            counts = []
            for mode in range(4, 10):
                pair = [data[f"pair{mode}_probe{on}"][:, column] for on in (0, 1)]
                assert all(np.all((t > 0) & (t <= 97)) for t in pair)
                off, on = [int(np.count_nonzero(t <= 96)) for t in pair]
                n = len(pair[0])
                elo, ehi = calibrated_interval(off, n, 24)
                plo, phi = calibrated_interval(on, n, 24)
                boxes.append((plo - ehi, phi - elo))
                gains.append((on - off) / n)
                counts.append([off, on])
            difference = gains[5] - gains[4]
            forecast = (gains[0] - gains[1] - gains[2] + gains[3]) / 12
            band = [boxes[5][0] - boxes[4][1], boxes[5][1] - boxes[4][0]]
            assert band[0] < difference < band[1] < 0 and forecast == -1 / 12
            assert gains[4:] == [1073 / 4096, 740 / 4096]
            endpoints[label] = dict(
                hits=counts,
                interaction=difference,
                joint_99=band,
                pure_prediction=forecast,
            )
    return endpoints


def area_at_fixed_volume():
    path = STUDY / "row27_metric/live_ruler"
    survey = load(path / "observations.json")
    edges = np.array(survey["edges"])
    adj = np.zeros((12, 12))
    adj[edges[:, 0], edges[:, 1]] = 1
    adj = adj + adj.T
    # Recover an ordinary regular shell using only its 30 measured adjacencies.
    eigenvalues, vectors = np.linalg.eigh(adj)
    pos = vectors[:, np.isclose(eigenvalues, math.sqrt(5))]
    pos *= 2 / np.linalg.norm(pos[edges[0, 0]] - pos[edges[0, 1]])
    assert np.allclose(np.linalg.norm(pos[edges[:, 0]] - pos[edges[:, 1]], axis=1), 2)
    rigidity = np.zeros((30, 12, 3))
    for i, (u, v) in enumerate(edges):
        rigidity[i, u] = (pos[u] - pos[v]) / 2
        rigidity[i, v] = -rigidity[i, u]
    faces = [
        triple
        for triple in combinations(range(12), 3)
        if all(adj[a, b] for a, b in combinations(triple, 2))
    ]
    region = {0, 5, 7}

    def fixed(slopes):
        velocity = np.linalg.lstsq(rigidity.reshape(30, 36), slopes, rcond=None)[
            0
        ].reshape(12, 3)
        vol = area = dvol = darea = 0.0

        def add_triangle(corners, speeds, factor):
            a, b, c = corners
            va, vb, vc = speeds
            normal = np.cross(b - a, c - a)
            variation = np.cross(vb - va, c - a) + np.cross(b - a, vc - va)
            length = np.linalg.norm(normal)
            return factor * length / 2, factor * np.dot(variation, normal) / (
                2 * length
            )

        for f in faces:
            points, moves = pos[list(f)], velocity[list(f)]
            a, b, c = points
            va, vb, vc = moves
            assigned = sum(u in region for u in f) / 3
            orient = np.dot(a, np.cross(b, c))
            change = (
                np.dot(va, np.cross(b, c))
                + np.dot(a, np.cross(vb, c))
                + np.dot(a, np.cross(b, vc))
            )
            vol += assigned * abs(orient) / 6
            dvol += assigned * np.sign(orient) * change / 6
            outer, douter = add_triangle(points, moves, assigned)
            area += outer
            darea += douter
            for i, j in combinations(range(3), 2):
                if (f[i] in region) != (f[j] in region):
                    inside, dinside = add_triangle(
                        [np.zeros(3), (points[i] + points[j]) / 2, points.mean(axis=0)],
                        [np.zeros(3), (moves[i] + moves[j]) / 2, moves.mean(axis=0)],
                        1,
                    )
                    area += inside
                    darea += dinside
        return float(darea - 2 * area * dvol / (3 * vol))

    dedicated = survey["results"]["designated"]
    edge_counts = np.array(dedicated["sensors"]["direct"]["counts"])
    probs = edge_counts[:, :, 0] / edge_counts.sum(axis=2)
    wait_runs = load(path / "timing.json")["runs"]
    durations = np.array(
        [[r["ticks"] / r["returns"] for r in edge] for edge in wait_runs]
    )

    def normalized_secant(q):
        return 32 * (q[:, 2] - q[:, 0]) / q[:, 1]

    measured = [fixed(normalized_secant(probs)), fixed(normalized_secant(durations))]
    response = (
        2
        * np.array(dedicated["post_activation_slopes"])
        / np.array(survey["reference_p"])
    )
    ideal = [fixed(response), fixed(-response)]
    point_in_band(measured[0], (-0.025925, -0.025443))
    point_in_band(measured[1], (0.024796, 0.026644))
    assert np.allclose(ideal, [-0.025684822, 0.025684822], atol=1e-8, rtol=0)
    return dict(
        area_slopes_from_edge_counts=measured,
        reference_differentials_from_30_responses=ideal,
    )


def sphere():
    planck_length = 1.616255e-35
    mpc = 3.0856775814913673e22
    c = 299792458.0
    rows = {}
    for level in (202, 212):
        n = 5 * 1.6309682414 * 4**level
        curvature = 3 * math.pi / (n * planck_length**2)
        rows[level] = dict(
            nats=n,
            lambda_m2=curvature,
            H_lambda_kms_Mpc=c * math.sqrt(curvature / 3) * mpc / 1000,
        )
    assert rows[212]["nats"] / rows[202]["nats"] == 4**10
    assert rows[202]["lambda_m2"] / rows[212]["lambda_m2"] == 4**10
    assert rows[202]["H_lambda_kms_Mpc"] / rows[212]["H_lambda_kms_Mpc"] == 2**10
    scale = 1e122 * planck_length**2
    sample = []
    with gzip.open(STUDY / "row28_level/bao-cmb-columns.txt.gz", "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            _, w, hubble, omega = map(float, line.split())
            sample.append((w, scale * 3 * omega * (1e3 * hubble / (mpc * c)) ** 2))
    weight = sum(w for w, x in sample)
    mean = math.fsum(w * x for w, x in sample) / weight
    std = math.sqrt(math.fsum(w * (x - mean) ** 2 for w, x in sample) / weight)
    theory = rows[202]["lambda_m2"] * scale
    offset = (theory - mean) / std
    assert len(sample) == 59891 and weight == 169444 and abs(offset + 4.2842892) < 1e-6
    q = 17 / 32
    anytime = q**30 / (1 - q**90)  # E_L=30*4^L; ratio at most q^(120-30)
    return dict(
        screen=rows,
        posterior=dict(
            rows=len(sample),
            weight=weight,
            mean=mean,
            sd=std,
            level202_offset_sd=offset,
            below_202_weight=sum(w for w, x in sample if x <= theory),
        ),
        tested_gateway_ever_stop_upper_bound=anytime,
    )


def main():
    output = {
        "OW-19": local_and_sky(),
        "OW-26": entropy_and_stress(),
        "OW-27": {"probe": independent_probe(), "area": area_at_fixed_volume()},
        "OW-28": sphere(),
    }
    print(json.dumps(output, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
