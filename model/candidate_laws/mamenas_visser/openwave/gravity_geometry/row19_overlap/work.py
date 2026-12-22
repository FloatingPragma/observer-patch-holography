"""Two live triangle contacts expose an outside spectrometer to a hidden pair orientation."""

import math
from functools import cache

import numpy as np
from scipy.spatial.transform import Rotation

from workspace import HERE, RER, digest, result
from model.candidate_laws.mamenas_visser import candidate as mv

PAIRS = tuple((a, b) for a in range(3) for b in range(3) if a != b)
H = np.array([math.comb(4, h) / 16 for h in range(5)])
EYE = np.eye(3)
REVERSE = np.array([(b - a) % 3 == 2 for a, b in PAIRS])
T = (2 * REVERSE.astype(float) - 1) / 3
OMEGA = math.log(1.5) / math.log(2)
ORD = np.array(
    [
        OMEGA
        if (a, b) == (0, 1)
        else 1 - OMEGA
        if (a, b) == (0, 2)
        else -1
        if (a, b) == (1, 2)
        else 0
        for a, b in PAIRS
    ]
)
EPS = 1 / 8
CAL = 2**40
HELD = 2**38
LOCAL = 2**19
# Bound counts for every calibration and confirmation across the complete setting ledger.
CAL_MAX = 10000
DIRECT_MAX = 400
E_CAL = math.sqrt(math.log(2 * CAL_MAX / 0.005) / (2 * CAL))
SIGNS = np.array([-1.0, 0.0, 1.0])


@cache
def turn(edge):
    return mv.seam_kraus(edge, math.sqrt(2))[0][:3, :3].real


def signed_axis(edge):
    v = Rotation.from_matrix(turn(edge)).as_rotvec()
    g = np.linalg.norm(v)
    n = v / g
    generator = 1j * mv.hat(n)
    _, modes = np.linalg.eigh(generator)
    return g, n, generator, modes


def dot_negative(source, probe):
    return float(np.clip((1 - abs(np.vdot(source, probe)) ** 2) / 2, 0, 0.5))


def probabilities(modes, probe):
    p = abs(modes.conj().T @ probe) ** 2
    return p / p.sum()


def clock(edge, rng):
    g, n, _, _ = signed_axis(edge)
    v = np.cross(n, EYE[np.argmin(abs(n))])
    v /= np.linalg.norm(v)
    w = np.cross(n, v)
    out = turn(edge) @ v
    p = np.array([(v @ out) ** 2, ((v + w) @ out) ** 2 / 2])
    hits = rng.binomial(CAL, p)
    estimate = 0.5 * math.atan2(2 * hits[1] / CAL - 1, 2 * hits[0] / CAL - 1)
    radius = 0.5 * math.asin(2 * math.sqrt(2) * E_CAL)
    assert abs(estimate - g) < radius
    return dict(
        ordered_seam=list(edge),
        quadrature_hits=hits.tolist(),
        reads=CAL,
        angle=estimate,
        radius=radius,
        formula=g,
    )


def coefficients(edges, clock_edge, level, rng):
    gamma, _, _, modes = signed_axis(clock_edge)
    init = modes[:, level]
    banks = []
    weights = []
    exact = []
    lines = np.zeros((2, 2, 3))
    measured = np.zeros((2, 2))
    for i in range(2):
        for j in range(2):
            final = (
                np.linalg.matrix_power(turn(edges[1]), j)
                @ np.linalg.matrix_power(turn(edges[0]), i)
                @ init
            )
            lines[i, j] = probabilities(modes, final)
    counts = np.array([[rng.multinomial(CAL, p) for p in row] for row in lines])
    measured[:] = counts @ SIGNS / CAL - SIGNS[level]
    # Independent ordinary contacts for each sharp source label and each known incoming probe frame.
    for h in range(5):
        ref = np.linalg.matrix_power(turn((0, 1)), h + 1)
        q1 = np.array([dot_negative(ref[:, lab], init) for lab in range(3)])
        q2 = np.array(
            [
                [
                    dot_negative(
                        ref[:, lab], np.linalg.matrix_power(turn(edges[0]), i) @ init
                    )
                    for lab in range(3)
                ]
                for i in range(2)
            ]
        )
        p1 = rng.binomial(CAL, q1)
        p2 = rng.binomial(CAL, q2)
        banks.append([p1.tolist(), p2.tolist()])
        w = []
        law = []
        for pair in PAIRS:
            a, b = [pair[edge[0]] for edge in edges]
            u = q1[a]
            v = q2[:, b]
            joint = np.array(
                [[(1 - u) * (1 - v[0]), (1 - u) * v[0]], [u * (1 - v[1]), u * v[1]]]
            )
            law.append(joint[:, :, None] * lines)
            um = p1[a] / CAL
            vm = p2[:, b] / CAL
            m = (1 - um) * (
                (1 - vm[0]) * measured[0, 0] + vm[0] * measured[0, 1]
            ) + um * ((1 - vm[1]) * measured[1, 0] + vm[1] * measured[1, 1])
            w.append(m)
        weights.append(w)
        exact.append(law)
    cond = np.einsum("h,habck->abck", H, np.array(exact))
    mat = np.einsum("abck,k->a", cond, SIGNS - SIGNS[level])
    weight = H @ np.array(weights)
    return (
        dict(
            calibration_minus=banks,
            booked_line_counts=counts.tolist(),
            single_pair_work_unitless=weight.tolist(),
        ),
        weight,
        mat,
        cond,
    )


def bank(pm, conditional, rng, size=HELD):
    # All pair labels and the four possible live work-probe booking words are retained.
    joint = conditional * pm[:, None, None, None]
    counts = rng.multinomial(size, joint.ravel() / joint.sum()).reshape(joint.shape)
    return counts


def energy(counts, level):
    return float(np.sum(counts * (SIGNS - SIGNS[level])) / counts.sum())


def discharge(r, cen, e, forward, level, g, stand, rng):
    edges = ((0, cen), (1, cen)) if forward else ((1, cen), (0, cen))
    cal, w, exact, conditional = coefficients(edges, e, level, rng)
    variations = {}
    for name, tangent in (("overlap", T), ("ordinary", ORD)):
        raw = [
            bank(np.ones(6) / 6 + sign * EPS * tangent, conditional, rng)
            for sign in (-1, 1)
        ]
        observed = (energy(raw[1], level) - energy(raw[0], level)) / (2 * EPS)
        forecast = tangent @ w
        target = tangent @ exact
        # Conditional calibration readings: per pair ≤2e(first)+2e(second)+2e(three-line mean).
        # Multiply by the L1 norm of the signed source variation. Convert with clock uncertainty.
        radius = (6 * E_CAL * np.sum(abs(tangent))) * (g + stand) + stand * abs(
            forecast
        )
        # Difference of two independent [0,2] variable means / (2 epsilon), Hoeffding.
        ow = math.sqrt(math.log(2 * DIRECT_MAX / 0.005) / HELD) / EPS
        ow = (g + stand) * ow + stand * abs(observed)
        obs = g * observed
        est = g * forecast
        assert abs(obs - g * target) <= ow and abs(est - g * target) <= radius
        variations[name] = dict(
            held=obs,
            held_99=[obs - ow, obs + ow],
            forecast=est,
            forecast_99=[est - radius, est + radius],
            analytic=g * target,
            signed_readings=[a.sum(axis=(0, 1, 2)).tolist() for a in raw],
        )
        if r:
            variations[name]["held_pair_contact_word_line_counts"] = [
                a.tolist() for a in raw
            ]
    zero = bank(np.ones(6) / 6, conditional, rng)
    summed = zero.sum(axis=(1, 2))
    signed_relative = energy(zero[REVERSE], level) - energy(zero[~REVERSE], level)
    model_delta = float(T @ exact)
    assert abs(signed_relative - model_delta) < 1e-4
    # With a common fixed fair booking law, the probe never sees either source label.
    # Averaging all words first leaves identical line probabilities in every fine column.
    ref = signed_axis(e)[3][:, level]
    frozen = np.mean(
        [
            probabilities(
                signed_axis(e)[3],
                np.linalg.matrix_power(turn(edges[1]), j)
                @ np.linalg.matrix_power(turn(edges[0]), i)
                @ ref,
            )
            for i in (0, 1)
            for j in (0, 1)
        ],
        axis=0,
    )
    frozen_draw = [rng.multinomial(HELD, frozen / frozen.sum()) for _ in (0, 1)]
    frozen_slope = g * ((frozen_draw[1] - frozen_draw[0]) @ SIGNS) / (HELD * 2 * EPS)
    exact_width = (g + stand) * math.sqrt(math.log(2 * DIRECT_MAX / 0.005) / HELD) / EPS
    assert abs(frozen_slope) < exact_width
    ov, ordinary = [variations[name] for name in ("overlap", "ordinary")]
    ow = ordinary["held_99"]
    cw = ov["held_99"]
    item = dict(
        probe_port=cen,
        spectral_seam=list(e),
        contact_order=[x[0] for x in edges],
        start_line=level - 1,
        slopes=variations,
        common_gain_prediction=[v / 3 for v in ow],
        overlap_minus_common_gain_99=[cw[0] - ow[1] / 3, cw[1] - ow[0] / 3],
        whole_reference_orientation_cross_work=g * signed_relative / 4,
        reference_orientation_line_counts=summed.tolist(),
        frozen_fair_booking_counts=[v.tolist() for v in frozen_draw],
        frozen_fair_slope=frozen_slope,
        zero_turn_signed_counts=[HELD if j == level else 0 for j in range(3)],
    )
    if r:
        item["isolated_ordinary_banks"] = cal
    return item


def literal(cen, e, level, rng):
    # One explicit vectorized screening run. This never draws from a computed terminal law.
    count = LOCAL
    a, b = rng.integers(0, 3, (2, count))
    accept = (rng.random(count) < 0.5) & (a != b)
    aa = a[accept]
    bb = b[accept]
    n = len(aa)
    h = 1 + np.sum(rng.random((n, 4)) < 0.5, axis=1)
    r = np.stack([np.linalg.matrix_power(turn((0, 1)), k) for k in range(6)])[h]
    qa = r[np.arange(n), :, aa]
    qb = r[np.arange(n), :, bb]
    modes = signed_axis(e)[3]
    probe = np.repeat(modes[:, level][None, :], n, axis=0)
    events = []
    source_records = []
    for position, (src, g) in enumerate(((qa, (0, cen)), (qb, (1, cen)))):
        p = (1 - abs(np.einsum("ij,ij->i", src.conj(), probe)) ** 2) / 2
        active = rng.random(n) < p
        probe[active] = probe[active] @ turn(g).T
        advanced = src.copy()
        advanced[active] = advanced[active] @ turn(g).T
        transported = r.copy()
        transported[active] = turn(g) @ transported[active]
        returned = np.einsum("nij,ni->nj", transported, advanced)
        probability = (abs(returned) ** 2).clip(0, 1)
        source_records.append(
            (rng.random((n, 1)) > probability.cumsum(axis=1)[:, :2]).sum(axis=1)
        )
        np.testing.assert_array_equal(source_records[position], (aa, bb)[position])
        events.append(int(active.sum()))
    pp = abs(probe @ modes.conj()) ** 2
    clicks = (rng.random((n, 1)) > np.cumsum(pp, axis=1)[:, :2]).sum(axis=1)
    bins = np.bincount(
        (source_records[0] * 3 + source_records[1]) * 3 + clicks, minlength=27
    ).reshape(3, 3, 3)
    return dict(
        draws=count,
        eligible=n,
        active_events=events,
        enroll_and_spectral_counts=bins.tolist(),
    )


def run():
    rng = np.random.default_rng(190035021)
    centers = sorted(
        {b for a, b in mv.LABELLING if a == 0} & {b for a, b in mv.LABELLING if a == 1}
    )
    clks = []
    rows = []
    for cen in centers:
        for e in (s for s in mv.LABELLING if cen in s and 0 not in s and 1 not in s):
            cl = clock(e, rng)
            clks.append(cl)
            for forward in (True, False):
                for level in (0, 2):
                    first = not rows
                    rows.append(
                        discharge(
                            first,
                            cen,
                            e,
                            forward,
                            level,
                            cl["angle"],
                            cl["radius"],
                            rng,
                        )
                    )
    ref = literal(centers[0], tuple(clks[0]["ordered_seam"]), 0, rng)
    primary = rows[0]
    actual = np.array(ref["enroll_and_spectral_counts"]).sum(axis=(0, 1))
    expected = np.array(primary["reference_orientation_line_counts"]).sum(axis=0) / HELD
    assert np.max(abs(actual / actual.sum() - expected)) < 0.007
    return dict(
        seed=190035021,
        calibration_trials=CAL,
        held_trials=HELD,
        calibration_error_per_scalar=E_CAL,
        fine_pair_order=[list(x) for x in PAIRS],
        slopes_in_units="radians per reference appointment per unit transfer; hbar=1",
        ordinary_transfer=ORD.tolist(),
        overlap_transfer=T.tolist(),
        references=clks,
        rows=rows,
        explicit_native_trials=ref,
        inputs={
            "law": digest(RER / "model/candidate_laws/mamenas_visser/candidate.py"),
            "herald": digest(HERE.parent / "heralded-balance.json"),
        },
    )


if __name__ == "__main__":
    result("row19_overlap/work", run())
