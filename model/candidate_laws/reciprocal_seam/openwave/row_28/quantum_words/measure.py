"""One-copy decoding at the two Level 202 writers, including launch ambiguity."""

from collections import Counter
from fractions import Fraction as Q
from importlib.util import spec_from_file_location, module_from_spec
from itertools import combinations
import json
from math import factorial, sqrt
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
from scipy.sparse import csr_matrix

from . import survey as s
from ..central_capacity import measure as previous

HERE = Path(__file__).resolve().parent
LDC = HERE.parents[6] / "large-defect-collider"
KAPPA = 18
WORD = (1, -1)


def load(script):
    spec = spec_from_file_location("quantum_words_" + script.stem, script)
    instance = module_from_spec(spec)
    spec.loader.exec_module(instance)
    return instance


def launches(edges, C):
    """Recompute the full returned swaps. Use only their changes, with a static pedestal."""
    assert s.digest(previous.RAW) == s.PRIOR["material_sha256"]
    graph, seams, rings, rim, incidence, k, _ = previous.survey(
        json.loads(previous.RAW.read_text())
    )
    assert list(map(list, rings)) == s.SOURCE
    stocks, base = previous.calibration(graph, seams, rings, rim, incidence, k)
    pulses = []
    for w in previous.WORDS:
        field = previous.write(graph, seams, rings, base, stocks, w)
        delta = {e: field.read(*e) - base.get(e, 0) for e in seams}
        x = np.array([int(delta.get(e, 0)) for e in edges])
        assert np.array_equal(x, 3 * (w[0] * C[:, 0] + w[1] * C[:, 2]))
        assert all(delta[e] == 0 for e in set(seams) - set(rim))
        pulses.append(x)
    return np.column_stack(pulses)


def local():
    cols, corners, dist = s.restore()
    edges = sorted(set.union(*(set(c) for c in cols)))
    C = np.array([[col.get(e, 0) for col in cols] for e in edges])
    assert np.max(abs(C).sum(1)) <= 2 and np.all(abs(C).sum(0) <= corners)
    assert np.all(np.array(corners[:3]) == 6)
    assert (C[:, :3].T @ C[:, :3]).tolist() == s.PRIOR["gram"]
    p = launches(edges, C)
    w = C[:, 0] - C[:, 2]
    a = np.array(corners) / 6
    light = load(LDC / "science/sphere_light/light.py")
    stepper = light.Stepper(SimpleNamespace(C=csr_matrix(C), area=lambda _: a))
    assert stepper.bound <= 12 and stepper.h == 1 / 3
    # The observable is the sum of signed outward readings around each launch hexagon.
    E = p.astype(float)
    B = np.zeros((len(cols), len(previous.WORDS)))
    first = p[:, previous.WORDS.index(WORD)]
    circulations = C.T @ w
    square = sum(
        Q(6 * int(x) ** 2, k) for x, k in zip(circulations, corners, strict=True)
    )
    delta = [
        -sum(
            Q(2 * int(C[i, j]) * int(circulations[j]), corners[j])
            for j in np.flatnonzero(C[i])
        )
        for i in range(len(edges))
    ]
    # Independent direct seam update. The initial contrast is 3 Cw.
    response = [int(x) + y for x, y in zip(first, delta, strict=True)]
    D = sum(int(x) * y for x, y in zip(w, response, strict=True))
    assert D == 36 - square / 3
    arms = []
    for i in range(2 * s.DEPTH + 1):
        # r_i is degree i, so the returned comparison has degree i+1.
        # The shortest omitted walk out and back is 2*DEPTH+2.
        if i == 1:
            np.testing.assert_allclose(
                E[:, previous.WORDS.index(WORD)],
                np.array(response, float),
                atol=1e-13,
                rtol=0,
            )
        by_arm = E.T @ C[:, [0, 2]]
        np.testing.assert_allclose(
            by_arm, by_arm[[8, 7, 6, 5, 4, 3, 2, 1, 0]] * (-1), atol=1e-12
        )
        np.testing.assert_allclose(
            by_arm, np.array(previous.WORDS) @ by_arm[[7, 5]], atol=1e-12
        )
        arms.append(np.rint(by_arm * 10**9).astype(int).tolist())
        stepper.step(E, B)
    initial = {e for e, x in zip(edges, first, strict=True) if x}
    leaked = [
        (list(e), str(y))
        for e, y in zip(edges, delta, strict=True)
        if e not in initial and y
    ]
    assert leaked
    return dict(
        surveyed_owners=len(json.loads((HERE / "ports.json").read_bytes())["rows"]),
        incident_faces_by_distance=dict(sorted(Counter(dist).items())),
        seams=len(edges),
        opposed_first_return=str(D),
        square_moment=str(square),
        isolated_first_return=12,
        extra_first_responses=leaked,
        order=previous.WORDS,
        signed_circulations_in_billionths=arms,
    ), square


def numeric_bound():
    """Rational checks for the display constants in the two-age receiver."""

    # Alternating Taylor series with a decreasing tail, upper at degree 20.
    def exp_hi(x):
        assert abs(x) <= 3
        return sum(x**j / factorial(j) for j in range(21))

    assert exp_hi(-Q(2598, 1000)) < Q(75, 1000)
    assert exp_hi(-Q(447, 1000)) < Q(64, 100)
    assert exp_hi(-Q(2128, 1000)) < Q(121, 1000)
    assert sum(Q((-4) ** j, factorial(2 * j)) for j in range(8)) > -Q(42, 100)
    assert sum(Q((-3) ** j, factorial(j)) for j in range(22)) > Q(49, 1000)
    # Rational loss bound after the two-age phase comparison.
    assert 1 - Q(64, 100) ** 2 - Q(121, 1000) ** 2 > Q(575, 1000)
    penalty = 2 * Q(75, 1000) ** 2 * Q(142, 100) ** 2
    assert Q(575, 1000) ** 2 - 2 * penalty > Q(533, 1000) ** 2
    P = Q(121, 1000) ** 2 + penalty / (Q(575, 1000) + Q(533, 1000))
    assert 1 - P > Q(982, 1000) ** 2
    return float(P)


def certify(square):
    # Bound x f(x), f(x)/x by the tangent and Jensen on x in [0,12].
    assert square <= 78 and Q(9, 1) / (Q(13, 2) * (1 - Q(13, 72))) > Q(1299, 1000) ** 2
    assert Q(1, 5) > Q(447, 1000) ** 2
    assert Q(9, 125) * Q(78 + 48, 72) ** 2 < Q(47, 100) ** 2
    assert Q(36, 5) < Q(27, 10) ** 2
    # g(x) = f(x)(1-x/18)^2. Enclose each unit bin by opposite endpoints.
    bins = [Q(36 * (i + 1), 35 - i) * (1 - Q(i, 18)) ** 4 for i in range(12)]
    assert max(bins) < Q(3, 2) ** 2
    assert Q(18) < Q(17, 4) ** 2
    edges = []
    delayed = []
    for x, y in combinations(previous.WORDS, 2):
        minus = sum((a - b) ** 2 for a, b in zip(x, y, strict=True))
        plus = sum((a + b) ** 2 for a, b in zip(x, y, strict=True))
        if minus <= 4:
            assert Q(27, 10) * minus / 4 < 3
            edges.append((x, y))
        else:
            assert (minus, plus) in [(5, 1), (8, 0)]
            assert (Q(3, 2) * minus + Q(17, 4) * plus) / 4 <= 3
            delayed.append((x, y))
    assert all(
        any(pair in edges for pair in combinations(subset, 2))
        for subset in combinations(previous.WORDS, 3)
    )
    assert all((a != c and b != d) for (a, b), (c, d) in delayed)
    assert Q(49, 1000) > 4 * Q(1, 100) * Q(99, 100)
    slack = numeric_bound()
    assert float(1 - 2 * 0.009) ** 2 < 1 - slack
    return dict(
        same_age_exclusions=len(edges),
        additional_two_step_exclusions=len(delayed),
        two_age_squared_distinguishability_loss_upper=round(slack + 1e-10, 10),
        worst_error_upper="0.009",
        max_ideal_joint_99_percent_words_by_age_span={
            "0": 2,
            "1": 2,
            "2_or_more_consecutive": 1,
        },
    )


def extension():
    """Independent ideal readout on a small passive completion. No extrapolation to a physical sphere."""
    cols, corners, _ = s.restore()
    edges = sorted(set.union(*(set(c) for c in cols)))
    C = np.array([[c.get(e, 0) for c in cols] for e in edges])
    extra = -C.sum(axis=1, keepdims=True)
    D = np.hstack((C, extra))
    # A single return face takes the exterior. This is only a numerical control.
    area = np.append(np.array(corners) / 6, abs(extra).sum() / 6)
    model = load(LDC / "science/pair_field/model.py")
    chart = SimpleNamespace(
        C=csr_matrix(D), G=csr_matrix((len(edges), 0)), area=area, F=len(area)
    )
    field = model.Field(chart)
    return {
        "scope": "Synthetic exterior only. Projector from the four calibrated overlaps.",
        **projectors(field, 3 * (C[:, 0] - C[:, 2])),
    }


def projectors(field, kick):
    modes = field.mode_kick(kick)
    mu = field.weights(modes) / KAPPA
    amps = np.sqrt(mu)
    rays = np.array(
        [
            sign * amps * np.exp(-1j * t * field.phi)
            for sign in [1, -1]
            for t in range(2)
        ]
    )
    gram = np.exp(rays.conj() @ rays.T - mu.sum())
    eig, U = np.linalg.eigh(gram)
    assert min(eig) > 0
    vectors = np.sqrt(eig)[:, None] * U.conj().T
    contrast = (vectors * np.array([1, 1, -1, -1])) @ vectors.conj().T
    spec, V = np.linalg.eigh(contrast)
    detector = V[:, spec > 0]
    plus = np.linalg.norm(detector.conj().T @ vectors, axis=0) ** 2
    errors = np.r_[1 - plus[:2], plus[2:]]
    assert max(errors) - min(errors) < 1e-11
    z = (mu * np.exp(-1j * field.phi)).sum()
    assert abs(z.imag + 1) < 1e-11
    r = np.exp(-2 * mu.sum())
    t = abs(gram[0, 1])
    u = abs(gram[0, 3])
    b = 1 + r * r - t * t - u * u
    cost = 2 * r * r * (1 - np.cos(2 * z.imag)) ** 2
    pred = 0.5 * (1 - sqrt(1 - u * u - cost / (b + sqrt(b * b - 2 * cost))))
    assert np.max(abs(errors - pred)) < 1e-11
    return dict(
        mean_quanta=round(float(mu.sum()), 10),
        signed_phase=round(float(z.imag), 10),
        individual_errors=np.round(errors, 10).tolist(),
    )


def complete_sphere():
    """Exact c2 chart, numerical c4 calibration and explicit Helstrom effects on a closed Level 1 sphere."""
    from ..vacuum_balance.measure import chart_and_pairs

    chart, _, model, info = chart_and_pairs(LDC)
    field = model.Field(chart)
    u = chart.C.toarray().astype(int)
    loops = [
        i for i in range(chart.F) if chart.corners[i] == 6 and abs(u[:, i]).sum() == 6
    ]
    held = []
    for a, b in combinations(loops, 2):
        stations = [
            sorted(map(int, set(chart.seams[u[:, i] != 0].ravel()))) for i in (a, b)
        ]
        if set(stations[0]) & set(stations[1]):
            continue
        assert len(stations[0]) == len(stations[1]) == 6
        weight = u[:, a] - u[:, b]
        circ = u.T @ weight
        moment = sum(
            Q(6 * int(x) ** 2, int(k)) for x, k in zip(circ, chart.corners, strict=True)
        )
        # Do not use a delay-averaged success criterion. Test all four conditional errors.
        result = projectors(field, 3 * weight)
        assert max(result["individual_errors"]) < 0.01
        variance = KAPPA / 2 * sum((field.mode_kick(weight) ** 2) / field.Om)
        bound = 9 * sqrt(9 / 125) * (float(moment) + 48)
        assert variance < bound
        # An independent check using bare co-moving field increments on the actual input.
        E = 3 * weight - u @ (circ / (3 * chart.area))
        assert abs(weight @ E - float(36 - moment / 3)) < 1e-11
        held.append(
            dict(
                faces=[int(a), int(b)],
                owners=stations,
                square_moment=str(moment),
                first_return=str(36 - moment / 3),
                variance=round(float(variance), 9),
                **result,
            )
        )
    assert len(loops) == 11 and len(held) == 47
    return dict(
        manifest=info["manifest_sha256"],
        pilot_sha256=info["archive_sha256"],
        elementary_loops=len(loops),
        nonoverlapping_pairs=len(held),
        moment_below_threshold=sum(Q(x["square_moment"]) <= 78 for x in held),
        all_errors_below=max(max(x["individual_errors"]) for x in held) + 1e-10,
        cases=held,
    )


def run():
    info, square = local()
    control = extension()
    assert max(control["individual_errors"]) < 0.009
    return dict(
        release=s.PRIOR["release"],
        manifests=s.PRIOR["manifests_sha256"],
        survey_sha256=s.digest(HERE / "ports.json"),
        engines={
            f: s.digest(LDC / "science" / f)
            for f in (
                "sphere_light/light.py",
                "pair_field/model.py",
                "pair_field/chart.py",
            )
        },
        records=info,
        closed_sphere=complete_sphere(),
        decoding=certify(square),
        control=control,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    target = HERE / "readings.json"
    out = json.dumps(run(), indent=2) + "\n"
    if sys.argv[1:] == ["--write"]:
        target.write_text(out)
    elif sys.argv[1:] or target.read_text() != out:
        raise SystemExit("Record mismatch")
    print(out[out.index('  "decoding"') :], end="")
