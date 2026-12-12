"""Fixed mean prices per seam under changes in a shared parity record."""

import argparse
from itertools import product
import json
from math import log, sqrt

import numpy as np
from scipy.linalg import hadamard
from scipy.optimize import linprog

from ....electric import CHARGE_THIRDS
from ...row_26.free_attraction.dipole import measure
from ...row_29.forced_step.forced_step import sphere_chart
from .release_response import check_direct, launch, stations
from .star_response import (
    HERE,
    RATE,
    T,
    chart,
    places,
    require,
    rounded,
    susceptibility,
    voltages,
)


def contrasts(n=8):
    """One orthonormal score for each subset. The empty set is row zero."""
    signs = np.array(list(product((1, -1), repeat=n)))
    basis = hadamard(len(signs))
    sizes = np.array([k.bit_count() for k in range(len(signs))])
    high = np.flatnonzero(sizes >= 4)
    for i in range(n):
        require(np.array_equal(basis[1 << (n - i - 1)], signs[:, i]), "Bit ordering")
    require(
        np.array_equal(basis @ basis.T, np.eye(len(signs)) * len(signs)),
        "Nonorthogonal",
    )
    return signs, basis.astype(float) / len(signs), high


def complement(g, m, blocked, a, b, signs, scores, incident, amount):
    """Level out every copy's price using reserved disjoint face circulations."""
    _, reverse, _ = chart.archive(chart.LEVEL)
    atlas = sphere_chart("Level 4", "archived enrollment", g, reverse, m)
    w = np.column_stack((np.ones(len(signs)), signs))
    nested = np.triu_indices(w.shape[1], 1)
    pair = w[:, nested[0]] * w[:, nested[1]]
    mat = np.zeros((w.shape[1], w.shape[1]))
    mat[nested] = (amount @ pair) / (2 * len(w))
    mat += mat.T
    require(
        np.max(abs((w @ mat * w).sum(axis=1) + amount.mean() - amount)) < 1e-9,
        "Nonquadratic price",
    )
    eigen, axes = np.linalg.eigh(mat)
    # Equal diagonal choice. The largest eigenvalue uses no compensating face.
    coeff = (w @ axes[:, :-1]) * np.sqrt((eigen[-1] - eigen[:-1]) / RATE)
    # Use the first disjoint six-seam faces with no shared probe or source.
    index = {edge: i for i, edge in enumerate(zip(a, b, strict=True))}
    used, faces, cycles = set(blocked), [], []
    for k, face in enumerate(atlas.curl):
        if len(face) != 6:
            continue
        seams = [atlas.seams[e] for e in face]
        owners = {i for edge in seams for i in edge}
        if used & owners:
            continue
        used.update(owners)
        faces.append(k)
        column = np.zeros(len(a))
        for edge, s in zip(seams, face.values(), strict=True):
            column[index[edge]] = s
        div = np.bincount(a, weights=column, minlength=len(g)) - np.bincount(
            b, weights=column, minlength=len(g)
        )
        require(np.max(abs(div)) == 0, "Charge on a remote cycle")
        cycles.append(column / np.linalg.norm(column))
        if len(faces) == signs.shape[1]:
            break
    basis = np.array(cycles)
    require(
        np.max(abs(basis @ basis.T - np.eye(len(faces)))) < 1e-10,
        "Coupled remote cycles",
    )
    require(np.max(abs(incident @ basis.T)) < 1e-10, "Non-gradient background")
    augmented = incident + coeff @ basis
    extra = RATE * (augmented**2 - incident**2)
    total = amount + extra.sum(axis=1)
    require(np.ptp(total) < 1e-9, "Ledger variance survived")
    require(np.max(abs(scores @ extra)) < 1e-9, "Seam price changed")
    return dict(
        faces=faces,
        initial_total=float(total.mean()),
        added_mean=float(extra.sum(axis=1).mean()),
        max_spread=float(np.ptp(total)),
        mean_per_seam_change=float(np.max(abs(scores @ extra))),
    )


def ledger(g, m, hubs, patterns, v, scores, points):
    """Restore all actual tips, including the correction local to each positive hub."""
    adj = chart.enroll_graph(g, m)
    a, b = adj.nonzero()
    select = a < b
    a, b = a[select], b[select]
    stocks = np.full((len(patterns), len(g)), 4)
    actual = (v @ patterns.T).T
    for col, h in enumerate(hubs):
        positive = patterns[:, col] == 1
        stocks[~positive, h] = 5
        for color, tip in enumerate(g[h], start=1):
            stocks[positive, tip] = color
        actual[positive, h] -= 1
    charge = np.asarray(CHARGE_THIRDS)[stocks]
    require(np.all(charge.sum(axis=1) == 0), "Unbalanced")
    require(
        np.max(abs(actual * adj.sum(axis=1).A1 - (adj @ actual.T).T - charge)) < 1e-9,
        "Voltage mismatch",
    )
    incident = actual[:, a] - actual[:, b]
    odd = 0.5 * (stocks[:, a] != stocks[:, b])
    electric = RATE * incident**2
    amount = electric.sum(axis=1) + odd.sum(axis=1)
    require(
        np.max(abs(electric.sum(axis=1) - RATE * (charge * actual).sum(axis=1))) < 1e-9,
        "Energy mismatch",
    )
    discrepancy = {}
    for label, panel in (
        ("oriented_flux", incident),
        ("electric", electric),
        ("exchange", odd),
    ):
        worst = float(np.max(abs(scores @ panel)))
        require(worst < 1e-10, "Prices changed")
        discrepancy[label] = worst
    margin = abs(amount[:, None] - amount[None, :])
    # Reversing all signs can be invisible to the complete static energy.
    # Count only different sign words modulo that reversal.
    i = np.arange(len(amount))
    different = (i[:, None] != i) & (i[:, None] != i[::-1])
    gap = float(margin[different].min())
    require(gap > 1e-8, "Unresolved static price")
    blocked = set(points) | {k for h in hubs for k in (h, *g[h])}
    return dict(
        seams=len(a),
        average_total=float(amount.mean()),
        min_single_copy=float(amount.min()),
        max_single_copy=float(amount.max()),
        maximum_per_seam_change=discrepancy,
        minimum_gap_ignoring_global_reversal=gap,
        equalized=complement(
            g, m, blocked, a, b, patterns[:, ::2], scores, incident, amount
        ),
    )


def work_response(fields, triples, scores):
    """Columns are the context-dependent responses of each translated triple."""
    h, x, y, _ = triples.T
    a = fields[h]
    delta = fields[x] - fields[y]
    unit = np.linalg.norm(a, axis=1)
    dot = (a * delta).sum(axis=1)
    angular = (
        T / sqrt(6) * np.divide(dot, unit, out=np.zeros_like(dot), where=unit > 1e-12)
    )
    weak = susceptibility() * T**2 / 6 * dot
    require(np.max(abs(scores @ weak.T)) < 1e-10, "Linear response changed")
    return angular.T


def read_motion(g, m, sources, probes, arms, points, volt):
    """Inward and transverse curvature changes on the matched 200 comparisons."""
    sites = stations(g, m, sources, probes, arms, points)
    apar = measure.instrument(4, RATE)
    controls = {}
    for h, (s, tree) in sites.items():
        frames = np.array([chart.xy(np.subtract(points[h], points[i])) for i in tree])
        potential = 2 * RATE * (volt[tree] - volt[h]).T
        kernels, witness = launch(potential, frames, apar)
        controls[h] = (s, frames, potential, kernels, witness)
    data, pairs = [], []
    for h, (s, frames, _, kernel, witness) in controls.items():
        for x, (t, frame2, price, _, _) in controls.items():
            if s != t or x == h:
                continue
            require(np.max(abs(frames - frame2)) < 1e-10, "Mismatched axes")
            check_direct(apar, frame2, witness, price[0])
            axis = chart.xy(np.subtract(points[x], points[h]))
            radius = np.linalg.norm(axis)
            radial = axis / radius
            acceleration = np.einsum("nkj,nj->nk", kernel, price)
            data.append(
                acceleration @ np.column_stack((radial, [-radial[1], radial[0]]))
            )
            pairs.append((h, x, radius))
    require(len(pairs) == 200, "Detector comparison changed")
    return np.array(data).transpose(1, 0, 2), np.array(pairs)


def summarize(panel, score, high, size, radius):
    """The Euclidean coefficient norm is the sharp local entropy bound."""
    sensitivities = score[high] @ panel
    u = np.linalg.svd(sensitivities, compute_uv=False)
    selected = high[0]  # last four signs in the pre-existing hash order
    product_score = score[selected] * len(panel)
    signed = score[selected] @ panel
    averages = []
    for lo, hi in ((1, 2), (2, 4), (4, 8), (8, 16)):
        band = (radius >= lo - 1e-10) & (radius < hi - 1e-10)
        if not band.any():
            continue
        block = panel[:, band].mean(axis=1)
        mean = block.mean()
        parity = score[selected] @ block
        # Use probabilities 3:1 in each direction. Both have the same entropy cost.
        for theta in (-0.5, 0.5):
            weighted = (1 + theta * product_score) @ block / len(block)
            require(
                abs(weighted - mean - theta * parity) < 1e-10, "Wrong parity prediction"
            )
        averages.append(
            dict(
                r_min=lo,
                r_below=hi,
                observations=int(sum(band)),
                baseline=float(mean),
                parity_slope=float(parity),
                rms_slope=float(np.linalg.norm(score[high] @ block)),
            )
        )
    require(u[1] > 1e-8, "One-dimensional response")
    return dict(
        first_observer_baseline=float(panel[:, 0].mean()),
        first_observer_slope=float(signed[0]),
        fixed_parity_positive=int(sum(signed > 1e-10)),
        fixed_parity_negative=int(sum(signed < -1e-10)),
        modes_above_1e_8=int(sum(u > 1e-8)),
        largest_two_singular_values=u[:2].tolist(),
        mean_by_radius=averages,
        high_order_even_scores=int(sum((i.bit_count() % 2 == 0) for i in high)),
        measurements=size,
    )


def uniformity(inward, pairs, score, high):
    """Can any price-preserving tilt give a common nonzero r times acceleration?"""
    count = len(inward)
    even = [i for i in high if i.bit_count() % 2 == 0]
    design = (score[even] @ inward) * pairs[:, 2]
    # For a vector b of ones, w = (I - projection)b annihilates every
    # response while w·b > 0. Holder bounds the worst mismatch to b.
    target = np.ones(len(pairs))
    fit = np.linalg.lstsq(design.T, target, rcond=1e-11)[0]
    weight = target - fit @ design
    weight /= np.sum(abs(weight))
    require(np.max(abs(design @ weight)) < 1e-12, "Failed cancellation")
    require(weight.sum() > 0.88, "Weak radial discrepancy")
    selected = np.flatnonzero(inward.max(axis=0) < -1e-10)
    # One unrelated feasibility control. Allow each even parity to vary.
    # Ask only for inward signs, without an amplitude or radial law.
    labels = score[even] * count
    test = linprog(
        np.r_[np.zeros(len(even)), -1.0],
        A_ub=np.vstack(
            [
                np.column_stack([-design.T * 1e6, target]),
                np.column_stack([-labels.T, np.zeros(count)]),
            ]
        ),
        b_ub=np.r_[np.zeros(len(pairs)), np.ones(count)],
        bounds=(None, None),
        method="highs",
    )
    require(test.success, "Could not check directional feasibility")
    if count == 32:
        require(
            np.min(weight) > 1e-7 and abs(test.fun) < 1e-9, "Lost positive cancellation"
        )
        positive = None
    else:
        # Move halfway from the independent reference, away from optimizer
        # zeros. Re-evaluate every reading on the actual words.
        law = score[0] + 0.5 * test.x[:-1] @ score[even]
        require(np.min(law) > 0 and abs(law.sum() - 1) < 1e-10, "Illegal tilt")
        for i in range(1, count):
            if i.bit_count() <= 3:
                require(abs(law @ score[i]) < 1e-12, "Changed preserved moments")
        change = ((law - 1 / count) @ inward) * pairs[:, 2]
        require(change.min() > 1e-10, "Missing all-inward control")
        positive = dict(
            min_r_delta_a=float(change.min()),
            max_r_delta_a=float(change.max()),
            entropy_nats=float(law @ np.log(law * count)),
        )
    return dict(
        always_outward=len(selected),
        first_outward=pairs[selected[0]].tolist(),
        first_upper_acceleration=float(inward[:, selected[0]].max()),
        cancellation_min_weight=float(weight.min()),
        worst_error_floor=float(weight.sum()),
        optimized_directional_control=positive,
    )


def trial(n):
    g, m, sources, probes, arms, triples, _, points = places()
    hubs = sources[: 2 * n]
    signs, score, high = contrasts(n)
    patterns = (signs[:, :, None] * np.array([1, -1])).reshape(len(signs), -1)
    basis = voltages(g, m, hubs, probes, arms, complete=True)
    prices = ledger(g, m, hubs, patterns, basis, score[high], points)
    volt = basis @ patterns.T
    work = work_response(volt[probes, None] - volt[arms], triples, score[high])
    motion, pairs = read_motion(g, m, sources, probes, arms, points, volt)
    require(abs((motion - motion[::-1])).max() < 1e-10, "Launch parity mismatch")
    trial = dict()
    for label, values in (("inward", motion[:, :, 0]), ("transverse", motion[:, :, 1])):
        trial[label] = summarize(values, score, high, len(pairs), pairs[:, 2])
    # The singular values diagnose whether interval means depend on a single
    # effective sign. There is no search over directions for a fit to a profile.
    bands = [
        motion[:, (pairs[:, 2] >= lo - 1e-10) & (pairs[:, 2] < 2 * lo - 1e-10), 0].mean(
            axis=1
        )
        for lo in (1, 2, 4, 8)
    ]
    survey = score[high] @ np.array(bands).T
    singular = np.linalg.svd(survey, compute_uv=False)
    require(singular[-1] > 1e-8, "Unresolved radial direction")
    response_table = {}
    if n == 5:
        # Complete even basis beyond the preserved moments. Direct test at
        # five simultaneous nonzero parity prices, none inferred from motion.
        keys = [int(i) for i in high if i.bit_count() == 4]
        coeff = score[keys] @ np.array(bands).T
        parity = np.array([1, -1, 1, -1, 1]) / 8
        prob = score[0] + parity @ score[keys]
        require(np.all(prob > 0) and prob.sum() == 1, "Illegal mixture")
        baseline = np.array(bands).mean(axis=1)
        predicted = baseline + parity @ coeff
        measured = np.array(bands) @ prob
        require(np.max(abs(predicted - measured)) < 1e-10, "Missing parity reading")
        response_table = dict(
            skipped_pair=[n - ((2**n - 1) ^ i).bit_length() + 1 for i in keys],
            inward_coefficients=coeff.tolist(),
            joint_parities=parity.tolist(),
            forecast=predicted.tolist(),
            observed=measured.tolist(),
        )
    return rounded(
        dict(
            manifest=chart.manifest(),
            paired_hubs=np.asarray(hubs).reshape(-1, 2).tolist(),
            tilt_first_hubs=hubs[-8::2],
            copies=len(patterns),
            contrast_dimension=len(high),
            theta=[-0.5, 0.5],
            relative_entropy_nats=(3 * log(1.5) + log(0.5)) / 4,
            prices=prices,
            first_pair=pairs[0].tolist(),
            first_triple=[probes[i] for i in triples[0, :3]],
            angular_work=summarize(
                work, score, high, len(triples), np.sqrt(triples[:, 3])
            ),
            motion=trial,
            radial_bin_singular_values=singular.tolist(),
            parity_response=response_table,
            radial_test=uniformity(motion[:, :, 0], pairs, score, high),
        )
    )


def run():
    return {"minimal": trial(5), "larger": trial(8)}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    data = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if cli.parse_args().verify:
        require(
            data == (HERE / "fixed-energy.json").read_text(),
            "Different fixed-price response",
        )
        print("Verified the fixed-price entropy and curvature comparisons")
    else:
        print(data, end="")
