"""Weigh a source switch and separate charge from common motion on the central marked edge."""

import argparse
from collections import Counter, deque
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import asin, ceil, floor, log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...row_27.marked_front import measure as marks
from ..mass_gravity.release.charged_reader import measure as meter

HERE = Path(__file__).resolve().parent
O, A = marks.O, marks.A
EMPTY, RED, UPPER, LOWER = 0, 1, 4, 5
Q = marks.CHARGE_THIRDS
R = meter.R
SHOTS = 2**29
DURATION = 0.125
# Six source/tag tomography pairs, six sharp-release counts, four independently counted clock banks
# (two durations in each source arm, eight quadratures each) and three two-setting positive controls.
MEANS = 6 * 2 + 6 + 4 * 8 + 3 * 2
ERR = sqrt(log(2 * MEANS / 0.01) / (2 * SHOTS))
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.diag([1.0, -1.0])


def route(graph, first, last, exclude=()):
    seen = {first, *exclude}
    queue = deque([[first]])
    while queue:
        p = queue.popleft()
        if p[-1] == last:
            return p
        for v in graph[p[-1]].values():
            if v in graph and v not in seen:
                seen.add(v)
                queue.append([*p, v])
    raise ValueError("Required source or reserve is unreachable")


def readings(graph, edges, faces, tag):
    stocks = dict.fromkeys(graph, UPPER)
    red_donors = (marks.LAUNCH[1], marks.SOURCE[0], marks.SPARE)
    for u in red_donors:
        stocks[u] = RED
    stocks[marks.NEGATIVE] = LOWER
    flux = Counter()
    for positive in red_donors:
        p = route(graph, positive, marks.NEGATIVE)
        for u, v in zip(p, p[1:]):
            flux[R.edge(u, v)] += 1 if u < v else -1
    # The established neutral source dipole and the rail address are disjoint.
    # Re-seat an existing charge via a reversible endpoint transposition; the
    # neutral vacancy is a separately prepared blank at O with zero charge.
    k = R.seal(stocks, flux, ())
    if tag == EMPTY:
        k = R.seal(stocks | {O: EMPTY}, flux, ())
    else:
        donor = marks.SPARE if tag == RED else marks.NEGATIVE
        path = route(graph, donor, O, {A, *marks.SOURCE})
        forward = list(zip(path, path[1:]))
        for u, v in forward + forward[-2::-1]:
            k = meter.swapped(k, u, v)
    assert dict(k[0]).get(O, UPPER) == tag and dict(k[0]).get(A, UPPER) == UPPER
    results = {}
    source0 = F(0)
    for switched in (False, True):
        key = meter.swapped(k, *marks.SOURCE) if switched else k
        field = marks.ElectricField(edges, dict(key[1]), faces=faces)
        assert all(
            q == Q[dict(key[0]).get(u, UPPER)] for u, q in field.divergence().items()
        )
        # At the switch the initial magnetic variables vanish. The two source
        # labels are singles, so ALL load-neighbour differences are unchanged.
        # All source exchanges are subsequently held. A downstream probe-rail
        # exchange has the same energetic diagonal in the two source arms.
        assert sorted((dict(key[0]).get(u, 4) for u in marks.SOURCE)) == [RED, UPPER]
        stored = sum(v * v / 2 for v in [F(field.read(*e)) for e in edges])
        if not switched:
            source0 = stored
        work = stored - source0
        assert field.read(*marks.SOURCE) == (0 if switched else 1)
        f0 = field.read(A, O)
        field.step(F(1, 3))
        f1 = field.read(A, O)
        labels = dict(key[0])
        states = R.seal(labels, {e: field.read(*e) for e in edges}, ())
        other = meter.swapped(states, A, O)
        # Keep the entire load neighbourhood, including the aux reader, while
        # holding all exchanging bonds except the actual source-facing rail.
        bonds = set(edges)
        park = bonds - {R.edge(A, O)}
        H = meter.probe.exact_column_block([other, states], bonds, park)
        J = -2 * H[0][1]
        d = H[0][0] - H[1][1]
        assert H[1][0] == H[0][1] and J == 1
        results[switched] = (d, J, f0, f1, work)
    return results


def outward(a, b, n=7):
    return [floor(a * 10**n) / 10**n, ceil(b * 10**n) / 10**n]


def hand(rng, chip, t):
    counts = rng.binomial(SHOTS, meter.spec.port_readings(chip, t))
    z = (counts[:, :, 0] / SHOTS - 1 / 6) + 1j * (counts[:, :, 1] / SHOTS - 1 / 6)
    increments = np.angle(z[1] * np.conjugate(z[0]))
    errors = np.sum(np.arcsin(sqrt(2) * ERR / np.abs(z)), axis=0)
    assert np.all(increments - errors > 0) and np.all(increments + errors < np.pi)
    lo = max((increments - errors) / meter.spec.GAPS)
    hi = min((increments + errors) / meter.spec.GAPS)
    assert lo < t < hi
    return dict(quadratures=counts.tolist(), interval=outward(lo, hi))


def observe(rng, H, t, initial, analyzer):
    psi = expm(-1j * t * H) @ initial
    mean = float(np.vdot(psi, analyzer @ psi).real)
    n = int(rng.binomial(SHOTS, (1 + mean) / 2))
    estimate = 2 * n / SHOTS - 1
    return n, [estimate - 2 * ERR, estimate + 2 * ERR]


def decode(rng, d, J, clock):
    H = np.array([[float(d), -float(J) / 2], [-float(J) / 2, 0.0]])
    plus = np.array([1.0, 1.0]) / sqrt(2)
    phase = np.array([1.0, 1j]) / sqrt(2)
    # +X is an equal-amplitude standing launch with zero initial current.
    # +Y independently refers the signed quadrature to the measured exchange.
    a, y = observe(rng, H, DURATION, plus, Y)
    b, z = observe(rng, H, DURATION, phase, Z)
    assert z[1] < 0
    values = [-i / j for i, j in product(y, z)]
    ratio = outward(min(values), max(values))
    assert ratio[0] <= float(d / J) <= ratio[1]
    # The same independent clock also calibrates the common guide exchange.
    # On the first half-quadrant, -Z = sin(J*t*w)/w for w=sqrt(1+r²).
    # A direct native norm bound before sampling excludes phase aliasing.
    assert DURATION * sqrt(float(d) ** 2 + float(J) ** 2) < np.pi / 2
    w0, w1 = omega_bounds(ratio)
    jj = outward(
        asin((-z[1]) * w0) / (clock[1] * w1), asin((-z[0]) * w1) / (clock[0] * w0)
    )
    assert jj[0] <= float(J) <= jj[1]
    return dict(
        standing_Y_positive=a,
        phase_Z_positive=b,
        detuning_over_exchange=ratio,
        calibrated_exchange=jj,
    )


def omega_bounds(ratio):
    return sqrt(
        1 + (min(abs(x) for x in ratio) if ratio[0] * ratio[1] > 0 else 0) ** 2
    ), sqrt(1 + max(abs(x) for x in ratio) ** 2)


def forecast(interval, ratio, J):
    w0, w1 = omega_bounds(ratio)
    assert w1 * interval[1] * J[1] < np.pi
    return outward(
        (np.sin(w0 * interval[0] * J[0] / 2) / w1) ** 2,
        (np.sin(w1 * interval[1] * J[1] / 2) / w0) ** 2,
    )


def held_release(rng, d, J, interval, ratio, measured_exchange):
    H = np.array([[float(d), -float(J) / 2], [-float(J) / 2, 0.0]])
    initial = np.array([0.0, 1.0])
    psi = expm(-1j * 0.4 * H) @ initial
    n = int(rng.binomial(SHOTS, float(abs(psi[0]) ** 2)))
    lower, upper = forecast(interval, ratio, measured_exchange)
    obs = outward(n / SHOTS - ERR, n / SHOTS + ERR)
    assert obs[0] <= upper and lower <= obs[1]
    return dict(inner_hits=n, predicted=[lower, upper], observed=obs)


def detect_common(rng, tag, aux):
    # Hold the main rail. Turn on ONLY the neighbouring native odd exchange
    # gate for theta. Its active two-stock block is the verified permutation.
    # On a +X standing launch the auxiliary transfer stays in the denominator.
    theta = 0.25
    assert (
        marks.swap_term(tag, UPPER).left == UPPER
        and marks.swap_term(UPPER, UPPER).left == UPPER
    )
    # Basis: inner tag, outer tag, auxiliary tag (each with its own flux).
    swap = np.array([[0, 0, 1], [0, 1, 0], [1, 0, 0]], float)
    start = np.array([1.0, 1.0, 0.0]) / sqrt(2)
    psi = expm(-1j * theta * (np.eye(3) - swap) / 2) @ start
    plus = (psi[0] - 1j * psi[1]) / sqrt(2)
    minus = (psi[0] + 1j * psi[1]) / sqrt(2)
    data = rng.binomial(SHOTS, [abs(plus) ** 2, abs(minus) ** 2]).tolist()
    effect = (data[0] - data[1]) / SHOTS
    assert abs(abs(plus) ** 2 - abs(minus) ** 2 - np.sin(theta) / 2) < 1e-13
    lo, hi = outward(effect - 2 * ERR, effect + 2 * ERR)
    assert lo > 0
    return dict(auxiliary=aux, readers=data, Y_interval=[lo, hi])


def experiment():
    raw = marks.clock.m.SAMPLE.read_bytes()
    sample = json.loads(raw)
    graph, edges, faces = marks.charts(sample)
    assert sample["manifests_sha256"] == marks.clock.m.st.MANIFESTS
    assert A in graph[O].values() and O in graph[A].values()
    aux = next(u for u in graph[A].values() if u not in {O, *marks.SOURCE})
    assert all(v in graph for u in [A, O, *marks.SOURCE] for v in graph[u].values())
    rng = np.random.default_rng(26075518)
    chip = meter.spec.hand_chip()
    clocks = {
        name: [hand(rng, chip, t) for t in (DURATION, 0.4)]
        for name in ("reference", "switched")
    }
    panels = {}
    for label, tag in (("red", RED), ("lower", LOWER), ("vacancy", EMPTY)):
        full = readings(graph, edges, faces, tag)
        inputs = [full[i][0] for i in (False, True)]
        f_before = full[True][2] - full[False][2]
        f_after = full[True][3] - full[False][3]
        assert f_before == 0 and f_after == -F(1, 9) and full[True][4] == -F(1, 2)
        assert inputs[1] - inputs[0] == Q[tag] * f_after
        arms = {}
        for key, (d, J, f0, f1, work) in full.items():
            own_clocks = clocks["switched" if key else "reference"]
            obs = decode(rng, d, J, own_clocks[0]["interval"])
            obs["held_sharp_release"] = held_release(
                rng,
                d,
                J,
                own_clocks[1]["interval"],
                obs["detuning_over_exchange"],
                obs["calibrated_exchange"],
            )
            arms["switched" if key else "reference"] = dict(
                probe_detuning=str(d),
                bare_exchange=str(J),
                rail_flux_before=str(f0),
                rail_flux_after=str(f1),
                **obs,
            )
        off, on = [r["detuning_over_exchange"] for r in arms.values()]
        dbox = outward(on[0] - off[1], on[1] - off[0])
        panels[label] = dict(
            tag=tag,
            charge_thirds=Q[tag],
            arms=arms,
            contrast=dbox,
            common_sensor_control=detect_common(rng, tag, aux),
        )
    charged = [panels[k]["contrast"] for k in ("red", "lower")]
    common = outward(*[(3 * charged[0][i] + charged[1][i]) / 4 for i in (0, 1)])
    neutral = panels["vacancy"]["contrast"]
    off = panels["vacancy"]["arms"]["reference"]
    predicted_ratio = outward(
        *[off["detuning_over_exchange"][i] + common[i] for i in (0, 1)]
    )
    predicted_arrival = forecast(
        clocks["switched"][1]["interval"], predicted_ratio, off["calibrated_exchange"]
    )
    held = panels["vacancy"]["arms"]["switched"]["held_sharp_release"]["observed"]
    assert max(predicted_arrival[0], held[0]) <= min(predicted_arrival[1], held[1])
    assert (
        all(r[0] <= 0 <= r[1] for r in [common, neutral])
        and charged[0][1] < 0 < charged[1][0]
    )
    return dict(
        release=sample["release"],
        manifests=sample["manifests_sha256"],
        material_sha256=sha256(raw).hexdigest(),
        source=list(marks.SOURCE),
        released_rail_outer_inner=[O, A],
        source_seam_flux_reference_switched=["1", "0"],
        source_switch_work="-1/2",
        source_to_oriented_rail_flux_before_after=["0", "-1/9"],
        optics_face_count=len(faces),
        clock_and_release=dict(owner=A, observed=clocks),
        shots_per_bank=SHOTS,
        joint_scalar_frequency_count=MEANS,
        joint_conditional_coverage=0.99,
        panels=panels,
        charged_common_intercept=common,
        held_neutral_intercept=neutral,
        neutral_prediction_using_only_charged_contrasts_and_neutral_reference=dict(
            detuning_over_exchange=predicted_ratio,
            arrival=predicted_arrival,
            held_arrival=held,
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--archive",
        type=Path,
        help="recheck the 110 native material rows on each mounted cut",
    )
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Keep verifications enabled")
    if args.archive:
        expected = json.loads(marks.clock.m.SAMPLE.read_bytes())
        assert json.loads(json.dumps(marks.clock.m.aperture(args.archive))) == expected
    payload = json.dumps(experiment(), indent=2) + "\n"
    dest = HERE / "readings.json"
    if args.write:
        dest.write_text(payload)
    elif dest.read_text() != payload:
        raise SystemExit("Central free-release receipt differs")
    print(
        "Verified the central source, both charged releases and the held neutral comparison."
    )
