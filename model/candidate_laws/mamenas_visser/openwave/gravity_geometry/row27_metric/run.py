"""Four-port causal, timed and angular record tests on the spatial entropy source."""

import argparse
import hashlib
import json
import math
import sys
from itertools import product
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation
from scipy.stats import beta

HERE = Path(__file__).resolve().parent
RER = HERE.parents[5]
sys.path.insert(0, str(RER))
from model.candidate_laws.mamenas_visser import candidate as law  # noqa: E402

PORTS = (0, 5, 7, 1)
EDGES = ((0, 5), (0, 7), (1, 5), (1, 7))
COORDS = np.array(list(product(range(3), repeat=4)))
EPS = 1 / 32
CAL = 2**27
CYCLES = 2**30
STOPS = 2**29
HELD = 2**34
SEED = 210527001
TAIL = 0.01 / 512
COST = np.array([0, 1, 1, 2])
IDENTITY = np.eye(3)
TURNS = [
    [
        law.seam_kraus(edge, math.sqrt(2))[sector][
            3 * sector : 3 * sector + 3, 3 * sector : 3 * sector + 3
        ].real
        for edge in EDGES
    ]
    for sector in (0, 1)
]


def ci(k, n):
    return np.array(
        [
            beta.ppf(TAIL / 2, k, n - k + 1) if k else 0.0,
            beta.ppf(1 - TAIL / 2, k + 1, n - k) if k < n else 1.0,
        ]
    )


def prior(t):
    a, b, c, _ = COORDS.T
    delta = np.where((a == 2) & (b < 2) & (c < 2), np.where(b == c, -1 / 6, 1 / 6), 0.0)
    value = np.full(81, 1 / 81) + t * delta
    assert min(value) > 0
    return value


def paths(launch):
    """Conditional sign likelihood from the actual sequence of local frame changes."""
    conditional = np.zeros((16, 81))
    for word in range(16):
        frame = [IDENTITY.copy() for _ in PORTS]
        if launch:
            frame[0] = TURNS[0][0].copy()
        likelihood = np.ones(81)
        for j, (p, q) in enumerate(EDGES):
            a, b = PORTS.index(p), PORTS.index(q)
            gram = (frame[a].T @ frame[b])[COORDS[:, a], COORDS[:, b]]
            negative = (word >> j) & 1
            likelihood *= np.clip((1 + (1 - 2 * negative) * gram**2) / 2, 0, 1)
            if negative:
                frame[a] = TURNS[0][j] @ frame[a]
                frame[b] = TURNS[0][j] @ frame[b]
        conditional[word] = likelihood
    np.testing.assert_allclose(conditional.sum(axis=0), 1.0, rtol=0, atol=1e-15)
    return conditional


def exterior(t, likelihood):
    # The exterior observer may retain its own prepared label and both of its marks.
    full = (likelihood * prior(t)).reshape(4, 4, 27, 3)
    return full.sum(axis=(1, 2))


def direct(t, launch, rng, n=2**17):
    """Independent shot-by-shot implementation, updating the material vectors themselves."""
    labels = COORDS[rng.choice(81, size=n, p=prior(t))]
    material = IDENTITY[labels].copy()
    if launch:
        material[:, 0] = material[:, 0] @ TURNS[0][0].T
    words = np.zeros(n, dtype=int)
    for j, (p, q) in enumerate(EDGES):
        a, b = PORTS.index(p), PORTS.index(q)
        overlap = np.einsum("ij,ij->i", material[:, a], material[:, b])
        active = rng.random(n) < np.clip((1 - overlap**2) / 2, 0, 1)
        material[active, a] = material[active, a] @ TURNS[0][j].T
        material[active, b] = material[active, b] @ TURNS[0][j].T
        words |= active.astype(int) << j
    return np.bincount(3 * (words >> 2) + labels[:, -1], minlength=12).reshape(4, 3)


def channel(tables, source_a, source_b):
    a = np.array(tables[source_a])
    b = np.array(tables[source_b])

    # The likelihood decision is frozen from the law before the held detector bank.
    def tv(x, y):
        return float(0.5 * np.abs(x - y).sum())

    return dict(
        first_including_own_label=tv(a[:2] + a[2:], b[:2] + b[2:]),
        both_signs_only=tv(a.sum(axis=1), b.sum(axis=1)),
        both_including_own_label=tv(a, b),
        second_only=tv(
            a.reshape(2, 2, 3).sum(axis=(1, 2)), b.reshape(2, 2, 3).sum(axis=(1, 2))
        ),
    )


def resident_material(tables, rng):
    """Read the resident's six-level polarization once, forgetting both seam signs."""
    response = np.zeros((4, 3, 3))
    for word, initial in product(range(4), range(3)):
        density = np.diag(np.eye(6)[initial])
        for j, edge in enumerate(EDGES[2:]):
            setting = math.sqrt(2) if word & (1 << j) else 0.0
            density = law.channel(law.seam_kraus(edge, setting), density)
        response[word, initial] = density.diagonal().real[:3]
    response = np.maximum(response, 0)
    np.testing.assert_allclose(response.sum(axis=2), 1.0, rtol=0, atol=2e-15)
    tables_known = {}
    held = {}
    for name, words in tables.items():
        tables_known[name] = np.einsum("we,weo->eo", words, response)
        # Draw fresh complete word/initial-label strata, then physically read only the output.
        strata = rng.multinomial(HELD, words.ravel() / words.sum()).reshape(4, 3)
        results = np.zeros((3, 3), dtype=np.int64)
        for w, e in product(range(4), range(3)):
            p = response[w, e]
            results[e] += rng.multinomial(strata[w, e], p / p.sum())
        held[name] = results
    comparisons = {}
    arms = [
        ("source", f"0:{-EPS}", f"0:{EPS}"),
        ("local_origin_control", "0:0.0", "1:0.0"),
    ]
    for name, left, right in arms:
        delta = tables_known[right] - tables_known[left]
        detectors = [
            ("final_label", np.tile(delta.sum(axis=0) > 0, (3, 1))),
            ("initial_and_final_labels", delta > 0),
            ("polarization_changed", ~np.eye(3, dtype=bool)),
        ]
        comparisons[name] = {}
        for detector, positive in detectors:
            lc = int(held[left][positive].sum())
            rc = int(held[right][positive].sum())
            left_ci = ci(lc, HELD)
            right_ci = ci(rc, HELD)
            band = [right_ci[0] - left_ci[1], right_ci[1] - left_ci[0]]
            assert band[0] > 0 and band[0] <= delta[positive].sum() <= band[1]
            comparisons[name][detector] = dict(
                left_clicks=lc,
                right_clicks=rc,
                per_arm=HELD,
                contrast=float(delta[positive].sum()),
                held_99=band,
            )
    return dict(
        comparisons=comparisons,
        resident_histograms={k: v.tolist() for k, v in held.items()},
        predicted_joint_initial_final={k: v.tolist() for k, v in tables_known.items()},
    )


def calibrated(r, axis, rng, phase_rng):
    ref = IDENTITY[np.argmin(abs(axis))]
    v = np.cross(axis, ref)
    v /= np.linalg.norm(v)
    orth = 1.0 - float((v @ r @ v) ** 2)
    count = int(rng.binomial(CAL, orth))
    # Survival of this bisector resolves the unsigned single-axis return:
    # its probability is (1+cos(alpha))^2/4.
    bisector = (v + axis) / math.sqrt(2)
    bisector_count = int(phase_rng.binomial(CAL, float((bisector @ r @ bisector) ** 2)))
    bisector_ci = ci(bisector_count, CAL)
    assert bisector_ci[0] > 0.25
    return dict(
        orthogonal_clicks=count,
        preparations=CAL,
        probability=orth,
        bisector_survivals=bisector_count,
        bisector_survival_99=bisector_ci.tolist(),
    )


def rotation_instrument(sector, rng):
    held_rng = np.random.default_rng(SEED + 20 + sector)
    r, s = TURNS[sector][2:]
    axes = []
    for turn in (r, s):
        rv = Rotation.from_matrix(turn).as_rotvec()
        axes.append(rv / np.linalg.norm(rv))
    first, second = axes
    a2 = float((first @ second) ** 2)
    axis_counts = rng.binomial(CAL, a2, size=2)
    ic = [ci(int(k), CAL) for k in axis_counts]
    contacts = [
        calibrated(turn, axis, rng, held_rng) for turn, axis in zip((r, s), axes)
    ]
    stop_ci = [ci(row["orthogonal_clicks"], CAL) for row in contacts]

    def forecast(x, y, axis2):
        # cos(alpha)>0 and cos(beta)>0 on the independently registered phase branch.
        h = 1 - (1 - math.sqrt(1 - x)) * (1 - math.sqrt(1 - y)) * (1 - axis2) / 2
        c = 2 * h * h - 1
        return (1 - (8 * c * c + 4 * c + 3) / 15) / 2

    axis_interval = [min(i[0] for i in ic), max(i[1] for i in ic)]
    extrema = [forecast(*v) for v in product(*stop_ci, axis_interval)]
    # Monotonicity holds on the entire observed boxes (relative angle is below pi/2).
    assert all(0 < k < 0.25 for k in extrema)
    band = [min(extrema), max(extrema)]
    fwd = s @ r
    rev = r @ s
    relative = rev.T @ fwd
    angle = float(Rotation.from_matrix(relative).magnitude())
    directions = law.port_vectors()[0].copy()
    directions /= np.linalg.norm(directions, axis=1)[:, None]
    predicted = (1 - (8 * math.cos(angle) ** 2 + 4 * math.cos(angle) + 3) / 15) / 2
    # Each read compares two separately prepared pointers by its actual native overlap.
    values = (
        1 - np.einsum("ij,ij->i", directions @ fwd.T, directions @ rev.T) ** 2
    ) / 2
    np.testing.assert_allclose(values.mean(), predicted, rtol=0, atol=4e-15)
    # Independent density-matrix detector on copies, including the six-level sector
    # pinching channel, actual reverse replay, and a uniform random pointer choice.
    forward_ops = [law.seam_kraus(edge, math.sqrt(2)) for edge in EDGES[2:]]
    native = []
    for pointer in directions:
        stock = np.zeros(6)
        stock[3 * sector : 3 * sector + 3] = pointer
        initial = np.outer(stock, stock)
        left = law.channel(forward_ops[1], law.channel(forward_ops[0], initial))
        right = law.channel(forward_ops[0], law.channel(forward_ops[1], initial))
        native.append((1 - float(np.trace(left @ right).real)) / 2)
    np.testing.assert_allclose(native, values, rtol=0, atol=2e-15)
    measured = int(rng.binomial(CAL, np.mean(native)))
    strata = held_rng.multinomial(CAL, [1 / 12] * 12)
    clicks = held_rng.binomial(strata, native)
    measured_interval = ci(measured, CAL)
    assert band[0] <= measured_interval[1] and measured_interval[0] <= band[1]
    # Zero-line self control and x/y/z source-independent axial reference.
    xyz = float((1 - np.mean(np.diag(relative) ** 2)) / 2)
    return dict(
        squared_axis_overlap=a2,
        zero_line_trials=CAL,
        zero_line_counts=axis_counts.tolist(),
        self_line_counts=[CAL, CAL],
        axis_simultaneous_99=axis_interval,
        isolated_stops=contacts,
        relative_rotation_radians=angle,
        active_swap_icosahedral=predicted,
        active_swap_xyz=xyz,
        calibrated_icosahedral_99=band,
        held_active_swap_count=measured,
        held_active_swap_99=ci(measured, CAL).tolist(),
        independent_direction_trials=strata.tolist(),
        independent_direction_swaps=clicks.tolist(),
    )


def stopped(p, tag, rng):
    hits = STOPS
    failures = int(rng.negative_binomial(hits, p[tag]))
    w = p.copy()
    w[tag] = 0
    misses = rng.multinomial(failures, w / w.sum())
    failed_ticks = int(misses @ COST)
    ticks = int(hits * COST[tag] + failed_ticks)
    # Exact negative-binomial inversion and bounded independent marks conditional on failures.
    pl = beta.ppf(TAIL / 2, hits, failures + 1)
    pu = beta.ppf(1 - TAIL / 2, hits, failures)
    span = float(np.ptp(np.delete(COST, tag)))
    error = span * math.sqrt(math.log(2 / TAIL) / (2 * failures))
    mean = failed_ticks / failures
    lo = COST[tag] + (1 - pu) / pu * max(0, mean - error)
    hi = COST[tag] + (1 - pl) / pl * min(2, mean + error)
    exact = float(p @ COST / p[tag])
    assert lo <= exact <= hi
    return dict(
        returns=hits,
        unsuccessful_cycles=failures,
        failed_words=misses.tolist(),
        total_local_ticks=ticks,
        estimated=ticks / hits,
        simultaneous_99=[lo, hi],
        exact=exact,
    )


def run():
    rng = np.random.default_rng(SEED)
    tables = {}
    banks = {}
    norms = []
    for launch in (False, True):
        kernel = paths(launch)
        for t in (-EPS, 0.0, EPS):
            key = f"{int(launch)}:{t}"
            p = exterior(t, kernel)
            tables[key] = p
            counts = rng.multinomial(CYCLES, p.ravel() / p.sum()).reshape(4, 3)
            raw = direct(t, launch, rng)
            np.testing.assert_allclose(raw / raw.sum(), p, rtol=0, atol=0.005)
            banks[key] = dict(
                exterior_signs_and_receiver_label=p.tolist(),
                counts=counts.tolist(),
                event_level_counts=raw.tolist(),
            )
            if not launch:
                norms.append(p.sum(axis=1))
    tests = {}

    def contrast(name, left, right):
        vals = channel(tables, left, right)
        binary = (tables[right] - tables[left]).sum(axis=1) > 0
        left_yes = int(np.array(banks[left]["counts"])[binary].sum())
        right_yes = int(np.array(banks[right]["counts"])[binary].sum())
        left_ci = ci(left_yes, CYCLES)
        right_ci = ci(right_yes, CYCLES)
        band = [right_ci[0] - left_ci[1], right_ci[1] - left_ci[0]]
        assert vals["first_including_own_label"] < 2e-15 and band[0] > 0
        tests[name] = dict(
            **vals,
            law_positive_words=np.flatnonzero(binary).tolist(),
            left_yes=left_yes,
            right_yes=right_yes,
            held_binary_contrast_99=band,
        )

    contrast("source_without_launch", f"0:{-EPS}", f"0:{EPS}")
    for t in (-EPS, 0.0, EPS):
        contrast(f"origin_rotation_t={t}", f"0:{t}", f"1:{t}")
    rotations = [rotation_instrument(i, rng) for i in range(2)]
    times = []
    for t, p in zip((-EPS, 0.0, EPS), norms):
        rows = [stopped(p, tag, rng) for tag in (1, 3)]
        hits = []
        for c in rotations:
            val = c["active_swap_icosahedral"]
            n11 = int(rng.binomial(HELD, p[3]))
            k = int(rng.binomial(n11, val))
            band = ci(k, HELD)
            assert band[0] <= p[3] * val <= band[1]
            hits.append(
                dict(
                    trials=HELD,
                    received_both_active=n11,
                    order_swap_clicks=k,
                    prediction=p[3] * val,
                    held_99=band.tolist(),
                )
            )
        times.append(
            dict(
                t=t,
                mean_ticks_per_two_contacts=float(p @ COST),
                tags=rows,
                held_order_banks=hits,
            )
        )
    ratios = []
    for i in range(2):
        lo, hi = times[0]["tags"][i]["simultaneous_99"]
        lu, hu = times[2]["tags"][i]["simultaneous_99"]
        ratios.append([lu / hi, hu / lo])
    assert ratios[0][1] < 1 < ratios[1][0]
    hdiff = []
    for i in range(2):
        lo, hi = times[0]["held_order_banks"][i]["held_99"]
        lu, hu = times[2]["held_order_banks"][i]["held_99"]
        hdiff.append([lu - hi, hu - lo])
        assert hu - lo < 0
    mp = HERE.parent / "spatial_stationarity"
    files = [
        RER / "model/candidate_laws/mamenas_visser/candidate.py",
        mp / "intervals.json",
    ]
    return dict(
        seed=SEED,
        native_schedule=EDGES,
        port_order=PORTS,
        exterior_word_order=["++", "-+", "+-", "--"],
        source_arms=[-EPS, 0.0, EPS],
        main_cycles=CYCLES,
        alpha_family=0.01,
        source_sha256={
            str(p.relative_to(RER)): hashlib.sha256(
                p.read_bytes()
            ).hexdigest()
            for p in files
        },
        banks=banks,
        channels=tests,
        gyroscopes=rotations,
        timing=times,
        both_source_ratio_intervals=ratios,
        source_order_click_contrast_99=hdiff,
        resident_polarization=resident_material(
            tables, np.random.default_rng(SEED + 1)
        ),
    )


def portable(x):
    if isinstance(x, dict):
        return {k: portable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [portable(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return float(f"{x:.12g}")
    if isinstance(x, np.integer):
        return int(x)
    return x


if __name__ == "__main__":
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    receipt = portable(run())
    output = HERE / "records.json"
    if options.write:
        output.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    else:
        assert receipt == json.loads(output.read_text())
    print(
        "Verified causal, timed and angular records on the four-port spatial entropy source."
    )
