"""What the work meter, the clock and the stationary charge field predict on the same supports."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, product
import json
import math
from pathlib import Path
from types import SimpleNamespace

import networkx as nx
import numpy as np
from scipy import sparse

from .....openwave.row_13.released_field.frozen_aperture import field_bounds, PRECISION
from ..weak_reactions.cascade import CAMERA, local_rows
from ..independent_energy.five import NAMES, PAIRS, doublets
from ..three_measurements.threshold.measure import bracket, gap_fraction
from .chart import Patch, dot, key, moments, tree_field

HERE = Path(__file__).resolve().parent
# The phase clock samples time h per update. 2 kappa = 36.
DEPTH = 6
H = F(1, 3)


def integrate(m):
    """theta_n / h = E' U_{n-1}(1-W/18) E / 36 from the paired-return identity."""
    a, b = [], [1]
    weights = []
    for _ in m:
        weights.append(sum(x * y for x, y in zip(m, b)) / 36)
        later = [0] * (len(b) + 1)
        for k, v in enumerate(b):
            later[k] += 2 * v
            later[k + 1] -= F(1, 9) * v
        for k, v in enumerate(a):
            later[k] -= v
        a, b = b, later
    return weights


def recover(sequence):
    """Antisymmetric finite difference of the unwrapped echo phases at the origin."""
    n = len(sequence)
    return sum(
        2 * (-1) ** (k + 1) * math.comb(2 * n, n - k) * x / k
        for k, x in enumerate(sequence, 1)
    ) / math.comb(2 * n, n)


def logarithm(m, theta_over_h):
    # arcsin(sqrt(x))/sqrt(x*(1-x)), x = W/36. Use positivity through the tail.
    a = F(1)
    total = 0
    for n, value in enumerate(m):
        total += a * value / 36 ** (n + 1)
        assert recover(theta_over_h[: n + 1]) == total
        a *= F(2 * n + 2, 2 * n + 3)
    tail = a * m[-1] / (3 * 36 ** len(m))
    return total, total + tail


def native_step(collider, patch, fields, theta):
    """Independently evaluate the Collider's field kernel, on the whole causal support."""
    path = collider / "science/pair_field/model.py"
    fingerprint = sha256(path.read_bytes()).hexdigest()
    assert (
        fingerprint
        == "4a99627d31b24ca568d602318a5ffd61cc7034011e5b878380b67c370d728a0c"
    )
    spec = spec_from_file_location("collider_pair", path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    faces = sorted(patch.touched)
    edges = sorted(set().union(*fields, *(patch.boundaries[f] for f in faces)))
    area = np.array([float(patch.area[f]) for f in faces])
    index = {e: k for k, e in enumerate(edges)}
    row, col, data = zip(
        *[
            (index[e], j, s)
            for j, f in enumerate(faces)
            for e, s in patch.boundaries[f].items()
        ]
    )
    C = sparse.csr_matrix((data, (row, col)), shape=(len(edges), len(faces)))
    # No artificial boundary condition enters moments through degree 2*DEPTH.
    kernel = SimpleNamespace(A=area, h=module.H, C=C, Ct=C.T)
    start = np.array([[float(f.get(e, 0)) for f in fields] for e in edges])
    E = start.copy()
    b = np.zeros((len(faces), len(fields)))
    initial = (E * E).sum(axis=0)
    measured = np.zeros(len(fields))
    error = 0.0
    for k in range(2 * DEPTH + 1):
        measured += (start * E).sum(axis=0) / 36
        target = np.array([float(t[k]) for t in theta])
        error = max(error, np.max(np.abs(measured - target)))
        E, b = module.Field.step(kernel, E, b)
        Q = (E * E).sum(axis=0) + ((area[:, None] * b - module.H * (C.T @ E)) * b).sum(
            axis=0
        )
        assert np.max(abs(Q - initial)) < 1e-10
    assert error < 1e-10
    return dict(
        model_sha256=fingerprint,
        comparisons=len(fields) * len(theta[0]),
        phase_and_work_tolerance=1e-10,
    )


def static(patch, setup):
    # Take the material graph actually visible. Include every missing outward link
    # in the lower bound. No capacity outside the camera is assumed for the upper bound.
    terminals = [*setup["chain"], *setup["references"]]
    source = setup["chain"][2]
    radius = 26
    retained = nx.single_source_shortest_path_length(patch.graph, source, radius)
    assert max(patch.rows[x][1] for x in retained) < 82
    graph = patch.graph.subgraph(retained)
    exits = {x: patch.graph.degree(x) - graph.degree(x) for x in graph}
    dual, upper, scope = field_bounds(graph, exits, terminals)
    bounds = []
    for pair in PAIRS:
        q = np.array([0 if j in pair else -3 for j in range(5)] + [1] * 9, dtype=object)
        assert sum(q) == 0
        lower, higher = [
            F(int(q @ form @ q), 36 * PRECISION**2) for form in (dual, upper)
        ]
        assert 0 < lower <= higher
        bounds.append((lower, higher))
    return bounds, dict(radius=radius, **scope)


def source_weights():
    _, _, columns = doublets()
    squared = [[int(v**2 * 4) for v in col] for col in columns.columnspace()]
    return [[F(x, sum(row)) for x in row] for row in squared]


def mean(weights, intervals):
    return tuple(
        sum(w * t[k] for w, t in zip(weights, intervals, strict=True)) for k in [0, 1]
    )


def box_test(weights, bounds, order):
    """The same ten conditional works enter all three means. Test all corners jointly."""
    L, B, _ = doublets()
    L = np.array(L.tolist(), dtype=object)
    B = np.array((2 * B).tolist(), dtype=object)
    denominator = math.lcm(
        *(value.denominator for interval in bounds for value in interval)
    )
    scaled = [[int(value * denominator) for value in interval] for interval in bounds]

    # Cauchy-Binet makes det(L diag(e) B) multi-affine.
    def determinant(matrix):
        a = matrix.copy().tolist()
        sign, prior = 1, 1
        for i in range(len(a) - 1):
            pivot = next((j for j in range(i, len(a)) if a[j][i]), None)
            if pivot is None:
                return 0
            if pivot != i:
                a[pivot], a[i] = a[i], a[pivot]
                sign = -sign
            for j in range(i + 1, len(a)):
                for k in range(i + 1, len(a)):
                    a[j][k], rem = divmod(a[i][i] * a[j][k] - a[j][i] * a[i][k], prior)
                    assert rem == 0
            prior = a[i][i]
        return sign * int(a[-1][-1])

    perms = []
    dets = []
    W = np.asarray([[int(12 * x) for x in weights[j]] for j in order], dtype=object)
    for corner in product(*scaled):
        x = np.asarray(corner, dtype=object)
        lo, mid, hi = W @ x
        assert lo < mid < hi
        perms.append(F(mid - lo, hi - lo))
        dets.append(determinant((L * x) @ B))
    assert min(dets) * max(dets) > 0 and len(dets) == 1024
    return dict(
        corners=len(dets),
        gap_fraction=bracket((min(perms), max(perms))),
        weak_leakage_determinant=bracket(
            [F(x, (2 * denominator) ** 5) for x in (min(dets), max(dets))]
        ),
    )


def compare_means(weights, bounds, lab):
    values = [mean(weight, bounds) for weight in weights]
    order = sorted(range(3), key=lambda j: values[j][0])
    table = dict(
        means=[bracket(v) for v in values],
        ascending_tags=["u" + str(2 * i) for i in order],
    )
    table.update(box_test(weights, bounds, order))
    fraction = table["gap_fraction"]
    if all(values[left][1] < values[right][0] for left, right in zip(order, order[1:])):
        lo, hi = gap_fraction([values[i] for i in order])
        assert lo - 1.0e-12 <= fraction[0] and fraction[1] <= hi + 1.0e-12
    assert fraction[0] > lab[1] and 1 - fraction[1] > lab[1]
    table.update(overlaps_lab_for_either_orientation=False)
    return table


def difference(left, right):
    return {
        e: left.get(e, 0) - right.get(e, 0)
        for e in set(left) | set(right)
        if left.get(e, 0) != right.get(e, 0)
    }


def clock_records(patch, fields, theta, weights):
    gamma = {}
    records = []
    for i, j in combinations(range(len(fields)), 2):
        d = difference(fields[i], fields[j])
        curvature = dot(d, patch.apply(d))
        assert curvature > 0
        # sqrt(w/(1-w/36)) >= w / sqrt(27/4) > 3 w / 8 for 0<=w<=9.
        lower = H**2 * F(3, 8) * curvature / 72
        gamma[i, j] = lower
        # n=1 visibility <= exp(-lower) <= 1/(1+lower).
        # At any n, Gamma(n) <= n h ||d||^2 / (2 kappa) * 2 / sqrt(3).
        # And |phase(n)-phase(n-1)| <= 2h (Q_i+Q_j)/sqrt(3).
        relative = [H * (a - b) for a, b in zip(theta[i], theta[j], strict=True)]
        increment_bound = H * F(7, 6) * (theta[i][0] + theta[j][0])
        assert (
            increment_bound < 3
            and max(abs(x - y) for x, y in zip(relative, [0] + relative))
            <= increment_bound
        )
        if i == NAMES.index("03") and j == NAMES.index("13"):
            # Adjacent-word test within the unfiltered middle history.
            assert dot(d, d) == 9
            assert relative[0] == 0 and relative[1] != 0
            records.append(
                dict(
                    upper_pairs=[NAMES[i], NAMES[j]],
                    angular_increment_upper=str(increment_bound),
                    first_gamma_lower=str(lower),
                    phase_radians=[str(x) for x in relative],
                    visibility_lower_for_every_readout=round(
                        math.exp(-len(relative) * float(H) * 9 * 7 / 216), 6
                    )
                    - 1.0e-6,
                    inferred_field_clock_difference_before_tail=str(
                        recover(relative) / H
                    ),
                )
            )
    assert records
    return_limits = []
    for p in weights:
        assert sum(p) == 1
        lost = sum(2 * p[i] * p[j] * x / (1 + x) for (i, j), x in gamma.items())
        assert lost > 0
        return_limits.append(str(lost))
    return dict(
        one_record_probability_outside_original_ray_at_least=return_limits,
        conditional_quadrature=records[0],
        different_words_checked=len(gamma),
    )


def run(args):
    paths = [
        HERE.parent / "defect_histories/readings.json",
        HERE.parent / "independent_energy/five.json",
    ]
    history, five = [json.loads(p.read_bytes()) for p in paths]
    raw = (args.collider / CAMERA).read_bytes()
    assert sha256(raw).hexdigest() == history["digests"]["camera"]
    assert history["manifests"][five["run"]] == five["manifest_sha256"]
    camera = json.loads(raw)["nodes"]
    if args.archive:
        local_rows(args.archive, camera)
    setup = history["weak_response"]
    patch = Patch(camera, setup["chain"][2])
    weights = source_weights()
    lab = tuple(F(str(x)) for x in five["lab_gap_fraction"])
    assert lab[0] > 0 and lab[1] < F(3, 50)
    stat, scope = static(patch, setup)
    panels = {}
    for balanced in (True, False):
        title = "balanced" if balanced else "tree"
        reference = five["collider"][title]
        fields = [
            tree_field(setup, [4 if j in pair else 5 for j in range(5)] + [4], balanced)
            for pair in PAIRS
        ]
        for field, expected in zip(fields, reference["twice_path_flux"], strict=True):
            twice = [
                2 * (1 if a < b else -1) * field.get(key(a, b), 0)
                for a, b in zip(setup["chain"], setup["chain"][1:])
            ]
            assert twice == expected
            assert (
                4 * dot(field, field) - sum(x * x for x in twice)
                == reference["common_exterior_times_144"]
            )
        ms = [moments(patch, e, DEPTH) for e in fields]
        theta = [integrate(m) for m in ms]
        checks = native_step(args.collider, patch, fields, theta)
        energies = [logarithm(m, t) for m, t in zip(ms, theta, strict=True)]
        work = [m[0] / 36 for m in ms]
        assert all(
            q < low and m < q
            for q, (low, high), (_, m) in zip(work, energies, stat, strict=True)
        )
        table = dict(
            work_by_word=list(map(str, work)),
            work_by_tag=[str(sum(w * q for w, q in zip(p, work))) for p in weights],
            clock_energy_by_word=[bracket(v) for v in energies],
            clock_energy_by_tag=compare_means(weights, energies, lab),
            ldc=checks,
        )
        if balanced:
            assert table["work_by_tag"] == ["239/72"] * 3
            table["release"] = clock_records(patch, fields, theta, weights)
        panels[title] = table
    return dict(
        release=history["release"],
        manifests=history["manifests"],
        camera_sha256=history["digests"]["camera"],
        chain=setup["chain"],
        reference_owners=setup["references"],
        upper_pairs=NAMES,
        tags=setup["channels"],
        mean_weights=[list(map(str, row)) for row in weights],
        lab_gap_fraction=five["lab_gap_fraction"],
        action_unit=18,
        h=str(H),
        face_survey=patch.summary(),
        depth=DEPTH,
        static_survey=scope,
        static_by_word=[bracket(v) for v in stat],
        static_by_tag=compare_means(weights, stat, lab),
        **panels,
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    output = json.dumps(run(args), indent=2) + "\n"
    if args.verify:
        assert output == (HERE / "readings.json").read_text()
        print("Verified compensated work, released field clocks and static bounds.")
    else:
        print(output, end="")
