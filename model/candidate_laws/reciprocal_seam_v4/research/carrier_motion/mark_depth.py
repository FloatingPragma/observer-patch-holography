"""From local projected mark readings to observer-centred ranges.

Three planar stations suffice for each team. Keep the corresponding-arm
ruler and the phase products as separate instruments. Each stop uses a
fresh preparation of the two disjoint, registered leaf contacts.
"""

import json
from math import log, pi

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import (
    aligned,
    depth,
    destinations,
    ends,
    free_ranges,
    fringes,
    meeting_source,
    sign_release,
    visit_clock,
)
from .registration import digest

LANDMARKS = ((1597151118, 1597151228, 1597150357), (1597151106, 1597172534, 1597150830))
# Four arrivals selected for their separation, before the comparison.
SHARED = (846, 17039, 20829, 17739)
J = np.diag([1.0, -1.0, -1.0, -1.0])


def preparation():
    src, board, reported, _, even = fringes.read()
    reg = meeting_source.read()
    assert src["manifest_sha256"] == reg["manifest_sha256"]
    near = meeting_source.inspect(reg)
    partner = {i: j for a, b in reg["links"] for i, j in ((a, b), (b, a))}
    keys = np.array([k for k, _, _ in reg["teams"][0]])
    origins = [src["receiver_offset"], depth.SECOND]
    frames = ends.calibration()[:2]
    chart = [
        destinations.chart(board, c, frames[i], bool(i)) / aligned.B
        for i, c in enumerate(origins)
    ]
    names = board[0]
    here = np.searchsorted(even, keys)
    assert np.array_equal(even[here], keys)
    start = [np.array(team["identified"])[here] for team in reported["local"]["traces"]]
    np.testing.assert_array_equal(start[0], start[1])
    links = np.array([[[i, partner[i]] for i in row] for row in start[0]])
    assert all(b in near[a] for a, b in links.reshape(-1, 2))
    assert all(len(set(row.ravel())) == 4 for row in links)
    ix = np.searchsorted(names, links)
    assert np.array_equal(names[ix], links)
    assert np.all(board[3][ix] == [0, 1])
    for k, (n, i, j) in enumerate(reg["teams"][0]):
        assert n == keys[k] and {i, j} == set(start[0][k])
    return src, keys, names, chart, links, ix


def check_signs(keys, links):
    # Only after forecasting the arrivals open the independent sign records.
    raw, _ = free_ranges.restore()
    for i, bank in enumerate(raw["banks"]):
        recovered = [
            free_ranges.identify(raw["sites"], *row, i) for row in bank["reports"]
        ]
        by_key = {
            k: pair
            for (k, code), (pair, ans) in zip(bank["check"], recovered, strict=True)
            if code == ans
        }
        assert np.array_equal([by_key[n] for n in keys], links[:, :, 1])
    return raw["manifest_sha256"]


def visits(links):
    # Relative to two background letters. Fixed charges and zero internal
    # flux make their common electric phase one. Both arms use the same gate.
    gates = []
    for a, b in links.reshape(-1, 2):
        model = Sector([(int(a), int(b))], {int(a): 2, int(b): 1}, [0])
        order = [
            next(i for i, w in enumerate(model.words) if w[model.owners.index(h)] == 2)
            for h in (a, b)
        ]
        gates.append(expm(-1j * model.hamiltonian)[np.ix_(order, order)])
    u = gates[0]
    assert np.max(abs(np.asarray(gates) - u)) < 1e-13
    # Two copies of the same leaf in a coherent product. The four entries
    # are ordered by arm first, then by incoming and outgoing holder.
    psi = np.array([1, 0, 1j, 0]) / np.sqrt(2)
    step = np.kron(np.eye(2), u)
    packets = np.stack([psi, step @ psi, step @ step @ psi])
    freq = abs(packets) ** 2
    np.testing.assert_allclose(
        freq, [[0.5, 0, 0.5, 0], [0.25] * 4, [0, 0.5, 0, 0.5]], atol=1e-13
    )
    return u, freq


def polarimeter(u):
    # For either leaf the other leaf carries the mark on half the releases.
    # In the other half keep coherence *within* the leaf, also at stop one.
    frame, tests = visit_clock.instruments()
    weights = np.array([0.25, 0.25, 0.5])

    def prob(b, m):
        return np.einsum("qij,aj,ai->aq", tests, m, b.conj())

    v = np.linalg.eigh(frame)[1][..., -1].reshape(-1, 3)
    rows = []
    for shift in (1, 2):
        w = np.roll(v.reshape(12, 3, 3), shift, axis=1).reshape(-1, 3)
        p = prob(v, v).real
        q = prob(w, w).real
        a = prob(v, w)

        def mean(x, y):
            return (x.T * np.tile(weights, 12)) @ y / 12

        rates = []
        for k in range(3):
            s, t = np.linalg.matrix_power(u, k)[:, 0]
            rates.append(
                (
                    mean(p, p)
                    + abs(s) ** 2 * mean(q, p)
                    + abs(t) ** 2 * mean(p, q)
                    + 2 * (s.conjugate() * t * mean(a.conj(), a)).real
                )
                / 2
            )
        rows.append(rates)
    return np.mean(rows, axis=0)


def clock(u):
    tests = polarimeter(u)
    fits = []
    for tape in tests:
        rho, err, gain = visit_clock.infer(tape)
        fits.append(visit_clock.fit(rho))
        assert err < 1e-12 and fits[-1]["departure"] < 1e-12
    # Phase read with two complementary detectors. Infer the positive
    # duration magnitude on the principal branch of the measured visit.
    s, t = u[:, 0]
    x = abs(s) ** 2 - abs(t) ** 2
    y = 2 * (s.conjugate() * t).imag
    angle = np.arctan2(y, x)
    gap = fits[0]["gap_from_sector_averages"]
    assert abs(angle - pi / 2) < 1e-12 and abs(gap - log(1.5)) < 1e-12
    assert np.max(abs(tests - tests[0])) < 1e-12
    return {
        "odd": round(fits[0]["odd"], 12),
        "active_interval": round(float(angle / gap), 12),
        "visit_contrasts": np.round([x, y], 12).tolist(),
        "gap": round(gap, 12),
        "inverse_norm": round(gain, 9),
        "pass_tables_sha256": digest_array(tests),
        "seven_holder_odd": 1 / 7,
    }


def digest_array(values):
    from hashlib import sha256

    return sha256(np.rint(values * 1e9).astype("<i8").tobytes()).hexdigest()


def ranges(x, landmarks, freq):
    # x has four candidate outcomes per preparation. On a terminal copy
    # there is ONE marked answer. Sum squares before taking the mean.
    sq = ((x[:, :, None] - landmarks) ** 2).sum(axis=-1)
    return np.einsum("tq,iqj->itj", freq, sq).reshape(-1, len(landmarks))


def locate(f, points):
    # No holder ID, orientation, mark frequency, sign or remote frame.
    axes = points[1:] - points[0]
    dot = (f[:, :1] - f[:, 1:] + (axes**2).sum(axis=1)) / 2
    dx = np.linalg.solve(axes, dot.T).T
    residual = f[:, 0] - (dx**2).sum(axis=1)
    assert residual.min() > 0
    return np.column_stack([dx + points[0], np.sqrt(residual)])


def cut(pos, origin):
    u = (pos[:, :2] - origin[:2]) / origin[2]
    h = pos[:, 2] / origin[2]
    w = (u * u).sum(axis=1) + h * h
    return np.column_stack([(w + 1) / 2, u, (w - 1) / 2])


def signal(x, origin, freq):
    # Direct response of a two-component analyser with an adjustable
    # reference. Each trial has a rank-one positive quadratic form.
    u = (x - origin[:2]) / origin[2]
    arm = np.stack([u[..., 0] + 1j * u[..., 1], np.ones(u.shape[:-1])], axis=-1)
    return np.einsum("tq,iqm,iqn->itmn", freq, arm, arm.conj()).reshape(-1, 2, 2)


def contrast(records, against):
    # Extremal ratios over all complex settings. Arbitrary positive
    # per-preparation gain disappears from the width of the log ratio.
    r = np.linalg.inv(np.linalg.cholesky(against))
    m = r[None] @ records[:, None] @ r.conj().swapaxes(-1, -2)[None]
    a, b = np.linalg.eigvalsh(m).transpose(2, 0, 1)
    assert a.min() > 0
    return 0.5 * np.log(b / a)


def square(y):
    return np.sum((y[:, None] - y) ** 2, axis=-1)


def profile(keys, names, chart, ix, freq, bank, centre):
    valid = np.isfinite(chart[:, 0])
    base = np.searchsorted(names, LANDMARKS[bank])
    assert np.array_equal(names[base], LANDMARKS[bank])
    # Omit the transverse layer coordinate for both the near and far marks.
    sites = chart[:, :2]
    x = sites[ix].reshape(len(keys), 4, 2)
    f = ranges(x, sites[base], freq)
    pos = locate(f, sites[base])
    other = np.flatnonzero(valid & ~np.isin(names, np.ravel(LANDMARKS)))
    # At all other registered stations the measured mean square is held out.
    err = 0.0
    for start in range(0, len(other), 1024):
        y = sites[other[start : start + 1024]]
        target = ranges(x, y, freq)
        model = ((pos[:, None, :2] - y) ** 2).sum(axis=-1) + pos[:, 2:] ** 2
        err = max(err, float(abs(model - target).max()))
    assert err < 2e-9
    c = pos[centre]
    direct = signal(x, c, freq)
    affine = cut(pos, c)
    normalized = affine / (pos[:, 2:] / c[2])
    assert np.max(abs(np.sum((normalized @ J) * normalized, axis=1) - 1)) < 1e-11
    # The two equivalent constructions meet only here.
    measured = contrast(direct, direct)
    cosh = normalized @ J @ normalized.T
    assert np.max(abs(cosh - np.cosh(measured))) < 2e-11
    return (
        pos,
        normalized,
        measured,
        {
            "station_ids": list(LANDMARKS[bank]),
            "test_stations": len(other),
            "training": np.round(f, 8).tolist(),
            "raw_sha256": digest_array(f),
            "centre_index": int(centre),
        },
    )


# The two diagonals of a rectangle, chosen on the enrolled first leaves.
TWINS = ((1597150767, 1597171991), (1597150761, 1597171997))


def twins(names, chart, links, freq):
    partners = dict(links.reshape(-1, 2).tolist())
    chosen = np.array([[[a, partners[a]] for a in pair] for pair in TWINS])
    sites = chart[np.searchsorted(names, chosen), :2]
    # Matched headings at both stops in the same order, east then west.
    increments = sites[:, :, 1] - sites[:, :, 0]
    np.testing.assert_allclose(increments[0], increments[1], atol=1e-11)
    x = sites.reshape(2, 4, 2)
    axes = np.eye(3, 2, k=-1)
    f = ranges(x, axes, freq)
    pos = locate(f, axes).reshape(2, 3, 3)
    np.testing.assert_allclose(pos[0, 0], pos[1, 0], atol=1e-10)
    np.testing.assert_allclose(pos[0, :, :2], pos[1, :, :2], atol=1e-10)
    rel = sites[:, :, 0] - pos[:, 0:1, :2]
    cov = (rel[..., 0] * rel[..., 1]).mean(axis=1)
    end = pos[:, 2, 2] ** 2
    np.testing.assert_allclose(
        end, pos[:, 0, 2] ** 2 + 1 - 2 * cov / (5 * np.sqrt(3)), atol=1e-10
    )
    return {
        "links": chosen.tolist(),
        "initial_xy_covariance": cov.round(9).tolist(),
        "depth_square": np.round(pos[:, :, 2] ** 2, 8).tolist(),
        "planar_displacement": np.round(increments.mean(axis=1), 8).tolist(),
    }


def stops(keys):
    return np.array([3 * list(keys).index(n) + 2 for n in SHARED])


def triplets(pos, d):
    # Stop one did not enter the fit of either endpoint.
    a, m, b = pos.reshape(-1, 3, 3).transpose(1, 0, 2)
    mid = (a[:, :2] + b[:, :2]) / 2
    depth2 = (a[:, 2] ** 2 + b[:, 2] ** 2) / 2 + np.sum((a[:, :2] - mid) ** 2, axis=1)
    assert abs(mid - m[:, :2]).max() < 1e-10
    assert abs(depth2 - m[:, 2] ** 2).max() < 1e-9
    i, j, k = np.arange(len(pos)).reshape(-1, 3).T
    early, late, whole = d[i, j], d[j, k], d[i, k]
    assert min(whole) > 0 and abs(early + late - whole).max() < 1e-11
    assert np.max(abs(np.sinh(early) * a[:, 2] - np.sinh(late) * b[:, 2])) < 1e-10
    # A which-holder read after the first visit leaves equal terminal
    # weights, hence repeats the midpoint at the second visit.
    return {
        "tested": len(i),
        "equal_steps": int((abs(early - late) < 1e-10).sum()),
        "largest_step_difference": round(float(max(abs(early - late))), 10),
        "min_exit_from_midpoint": round(float(min(late)), 10),
        "path_excess_bound": 1e-11,
    }


def reconcile(keys, left, right, dt):
    p, u, d, _ = left
    q, v, e, _ = right
    refs = stops(keys)
    others = np.setdiff1d(np.arange(len(p)), refs)
    # The full optical frame map uses only four matched arrivals.
    transform = np.linalg.solve(u[refs], v[refs])
    assert abs(transform @ J @ transform.T - J).max() < 1e-10 and transform[0, 0] > 0
    assert abs(u @ transform - v).max() < 1e-10
    # Predict using team A's contrasts against four references only.
    g = np.cosh(d[np.ix_(others, refs)])
    forecast = g @ np.linalg.solve(np.cosh(d[np.ix_(refs, refs)]), g.T)
    assert abs(forecast - np.cosh(e[np.ix_(others, others)])).max() < 1e-10
    assert abs(d - e).max() < 1e-11
    # The second bank relabels the planar frame as well. Fit the flat
    # map independently without using any optical coordinates.
    frame = np.linalg.solve(np.column_stack([p[refs], np.ones(4)]), q[refs])
    a, t = frame[:3], frame[3]
    assert abs(a @ a.T - np.eye(3)).max() < 1e-10
    assert abs(p @ a + t - q).max() < 1e-10

    def speed(y):
        z = y.reshape(-1, 3, y.shape[1])
        return (z[:, 2] - z[:, 0]) / (2 * dt)

    assert np.max(abs(speed(p) @ a - speed(q))) < 1e-10

    # The projective coordinate changes nonlinearly. Transform both
    # readings before forming a finite velocity.
    def ball(y):
        return y[:, 1:] / y[:, :1]

    assert np.max(abs(speed(ball(u @ transform)) - speed(ball(v)))) < 1e-10
    assert np.max(abs(speed(u) @ transform - speed(v))) < 1e-10
    # Raw cuts have T-Z=1. Their intrinsic Minkowski intervals lack
    # the third coordinate until a clock normalization is supplied.
    arrival = p[2::3]
    assert len(np.unique(p.round(7), axis=0)) == len(p)
    assert (
        abs(
            (square(arrival) / np.outer(arrival[:, 2], arrival[:, 2]) / 2 + 1)
            - np.cosh(e[2::3, 2::3])
        ).max()
        < 1e-10
    )
    return {
        "matched_arrivals": list(SHARED),
        "hyperbolic_frame": transform.round(10).tolist(),
        "reference_singular_min": round(
            float(np.linalg.svd(u[refs], compute_uv=False).min()), 9
        ),
        "flat_frame": frame.round(10).tolist(),
        "held_out_distances": len(others) * (len(others) - 1) // 2,
        "unique_stops": len(p),
        "velocity_rank": int(np.linalg.matrix_rank(speed(p))),
        "velocity_singular_values": np.linalg.svd(speed(p), compute_uv=False)
        .round(9)
        .tolist(),
        "max_ball_speed_difference_before_mapping": round(
            float(np.max(abs(speed(ball(u)) - speed(ball(v))))), 10
        ),
        "transfer_error_bound": 1e-10,
    }


def run():
    src, keys, names, chart, links, ix = preparation()
    u, freq = visits(links)
    times = clock(u)
    refs = stops(keys)
    teams = [
        profile(keys, names, table, ix, freq, i, refs[i])
        for i, table in enumerate(chart)
    ]
    combined = reconcile(keys, *teams, times["active_interval"])
    p, _, d, _ = teams[0]
    out = triplets(p, d)
    assert triplets(teams[1][0], teams[1][2]) == out
    assert check_signs(keys, links) == src["manifest_sha256"]
    # Test against the fourth coordinate of the corresponding-arm ruler.
    ends2 = chart[0][ix[:, :, 1], :2]
    full = square(ends2[:, 0]) / 2 + square(ends2[:, 1]) / 2
    alt = square(p[2::3])
    assert np.min(full - alt) > -1e-9
    delta = (ends2[:, 1] - ends2[:, 0]) / 2
    held = np.triu(full - alt > 1e-9, 1)
    lost = delta[:, 0] ** 2
    assert np.max(abs(lost + delta[:, 1] ** 2 - p[2::3, 2] ** 2)) < 1e-9
    sample = list(keys).index(209)
    t = slice(3 * sample, 3 * sample + 3)
    return {k: src[k] for k in ("release", "run", "seed", "manifest_sha256")} | {
        "source_sha256": digest(meeting_source.FILE),
        "inputs_unpacked_sha256": [fringes.PIN, free_ranges.PIN],
        "transfer_sha256": sign_release.PIN,
        "clock": times,
        "frames": combined,
        "middle_prediction": out,
        "orientation": {
            "misaligned": int((lost > 1e-9).sum()),
            "arrival_ranges_changed": int(held.sum()),
            "largest_square_difference": round(float(np.max(full - alt)), 9),
            "controls": twins(names, chart[0], links, freq),
        },
        "example": {
            "release": 209,
            "stops": p[t].round(9).tolist(),
            "optical_distances": d[t, t].round(10).tolist(),
            "velocity": np.round(
                (p[t][-1] - p[t][0]) / (2 * times["active_interval"]), 10
            ).tolist(),
        },
        "order": keys.tolist(),
        "records": [team[-1] for team in teams],
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
