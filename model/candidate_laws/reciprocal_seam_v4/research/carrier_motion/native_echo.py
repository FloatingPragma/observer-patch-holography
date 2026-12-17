"""Two ends range stored pairs by a signed command at one occupied port.

Fresh strict launches, a local colour instrument, then the unchanged v4
exchange layers. No planar transfer kernel or propagation length is read.
"""

import json
from itertools import product

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix

from ... import charts
from ...dynamics import CHARGE_THIRDS, PHASE_DENOMINATOR, RATE
from . import flight, range_panels, strand_clock, strand_range, transit_limits
from . import strand_motion as motion
from .registration import HERE, digest

AXES = flight.spectrum()
OPP = np.array(charts._opposites())
CHOICE = np.array([pi for pi, _, _ in charts.lifts()])[::2]
ENDS = (0, 4)
SEED = 202612161431
N = 2**36
TOL = 2.1e-5
TARGET = 0.08
PANEL = ("A", "E")
PORTS = np.arange(12)


def codes(W):
    return W @ (6 ** np.arange(5))


def full():
    # The feedback can put two colours in the same basis ray. Include
    # every inventory of the three colour slots. The 4,5 pair is conserved.
    s, w, _, x = motion.apparatus()
    slots = np.array([np.nonzero(u < 4)[0] for u in w])
    mask = np.all(np.take_along_axis(w, slots, axis=-1) == [1, 2, 3], axis=1)
    W = np.repeat(w[mask], 27, axis=0)
    W[W < 4] = np.tile(list(product([1, 2, 3], repeat=3)), (20, 1)).ravel()
    ix = np.full(6**5, -1, dtype=int)
    ix[codes(W)] = np.arange(540)
    assert np.unique(codes(W)).size == 540
    ids = motion.born.archive()[0]["guide"]
    charges = np.asarray(CHARGE_THIRDS)[W]
    field = np.cumsum(charges, axis=1)
    assert np.all(field[:, 4] == 0)
    price = (field**2).sum(axis=1) / PHASE_DENOMINATOR
    inventory = codes(np.sort(W, axis=-1))
    ops = []
    for layer in s.layers:
        h = np.diag(price)
        for u in layer:
            a, b = [ids.index(i) for i in s.edges[u]]
            assert b == a + 1
            D = W.copy()
            D[:, [a, b]] = D[:, [b, a]]
            h[np.arange(540), np.arange(540)] += RATE
            h[np.arange(540), ix[codes(D)]] -= RATE
        U = np.zeros((540, 540), complex)
        for key in np.unique(inventory):
            j = np.where(inventory == key)[0]
            U[np.ix_(j, j)] = expm(-1j * h[np.ix_(j, j)])
        ops.append(csr_matrix(U))
    t = ix[codes(w)]
    cycle = ops[2] @ ops[1] @ ops[0]
    np.testing.assert_allclose(
        cycle.toarray()[np.ix_(t, t)], motion.unitary(s), atol=1e-13
    )
    z = np.zeros(540, complex)
    z[t] = x
    loc = []
    for j in range(5):
        names = W[W[:, j] == 1]
        B = names[None, :, :] + np.arange(3)[:, None, None] * np.eye(5, dtype=int)[j]
        loc.append(ix[codes(B)])
    return W, np.array(loc), z, ops


def command(z, loc):
    # Three Kraus outputs per attempted command. Leave failed detections
    # and both weak labels alone. No data are conditioned on arrival.
    rays = np.linalg.eigh(AXES)[1][:, :, -1]
    B = np.zeros((5, 12, 3, 540), complex)
    B[:, :, 2, :] = z
    for j, h in enumerate(loc):
        yes = rays.conj() @ z[h]
        no = rays @ z[h]
        B[j][:, :2, h] = np.einsum("si,sck->scik", rays, np.stack([yes, no], axis=1))
        B[j, :, 2][:, h] -= np.einsum("sij,jk->sik", AXES + AXES.conj(), z[h])
    np.testing.assert_allclose((abs(B) ** 2).sum(axis=(2, 3)), 1, atol=1e-13)
    return B.reshape(-1, 540).T


def receiver(B, h):
    v = B[h].reshape(3, -1, 5, 12, 3)
    D = np.einsum("iksqc,jksqc->sqij", v, v.conj())
    probs = np.einsum("pij,sqji->sqp", AXES, D).real
    assert probs.min() > -1e-14
    probs = probs.clip(0)
    return np.stack(
        [probs, probs[:, :, OPP], np.maximum(0, 1 - probs - probs[:, :, OPP])], axis=-1
    )


def average(table):
    # Simultaneous inverse permutations of questions are exactly the
    # common rotation of the three launch colours, by covariance.
    return np.mean([table[:, :, v, :, :][:, :, :, v, :] for v in CHOICE], axis=0)


def contrast(P):
    M = P[..., 0] - P[..., 1]
    return M - M[:, :, OPP, :]


def trial():
    W, loc, z, ops = full()
    for gate in ops:
        z = gate @ z
    B = command(z, loc)
    G = np.einsum("pij,qji->pq", AXES, AXES - AXES.conj()).real
    assert len(set(map(tuple, CHOICE))) == 60
    np.testing.assert_allclose(G @ G, 4 * G, atol=1e-13)
    starts = []
    for step in range(10):
        if step:
            B = ops[(step - 1) % 3] @ B
        table = np.stack([receiver(B, loc[h]) for h in ENDS])
        P = average(table)
        C = contrast(P)
        gain = C[:, :, 0, 0]
        np.testing.assert_allclose(C, gain[:, :, None, None] * G, atol=2e-13, rtol=0)
        starts.append(gain)
    starts = np.array(starts)
    first = np.argmax(abs(starts) > 1e-11, axis=0)
    off = contrast(table)
    residue = abs(off - C).max()
    assert residue > 0.1 and gain.min() > 0.087
    assert first[0, 4] == 8 and first[1, 0] == 6
    return P, {
        "native_words": len(W),
        "first": first.tolist(),
        "gains": starts.tolist(),
        "unaveraged_change": float(residue),
    }


def counts(prob, rng):
    # Independent replicas for each mean. Outcome 0 includes the
    # colour-orthogonal clicks, both weak marks and any missed pulse.
    a = rng.binomial(N, prob[..., 0])
    b = rng.binomial(N - a, prob[..., 1] / (1 - prob[..., 0]))
    return np.stack([a, b, N - a - b], axis=-1)


def trit(rows):
    return (rows[..., 0] - rows[..., 1]) / N


def blind_gains(P, rng):
    # One reference question per site. Use no sender name or relative
    # orientation in forming the norm of the twelve correlations.
    ys = counts(P[:, :, [0, OPP[0]], :, :], rng)
    c = trit(ys)
    gains = np.linalg.norm(c[:, :, 0] - c[:, :, 1], axis=-1) / 2
    assert np.min(gains) > TARGET
    return gains, ys


def records():
    # Read the prefix count from the flux residue alone, without
    # distinguishing the order of the two weak marks. V uses the
    # spectator flag as well. These are the coarse records at a stop.
    s, w, y, _x = motion.apparatus()
    edges = [(motion.born.archive()[0]["guide"].index(a)) for a, _ in s.edges]
    F = np.array(s.fluxes)[:, np.argsort(edges)]
    n = (np.arange(1, 5) - F) % 3
    v = np.arange(1, 5) - n - np.cumsum(w == 1, axis=1)[:, :4]
    flags = []
    for count, site in [(n, 0), (v, 1)]:
        d = np.array(motion.JOINT)[y, site]
        flags.append(
            np.stack([np.unique(count[d == j], axis=0).reshape(4) for j in range(10)])
        )
    np.testing.assert_array_equal(*flags)
    pop = motion.stops(9)[9]
    # All ten assignments are available on terminal releases.
    rates = np.stack([np.bincount(np.array(motion.JOINT)[:, j], pop) for j in (0, 1)])
    assert rates.min() > 0
    return flags[0], rates


def anonymous(P, attenuation, contacts, profiles):
    # Two windows per stop, in unrevealed order. On each fresh release
    # choose ONE mouth uniformly. It either transmits the order with
    # its local orientation or randomizes the sign. Neither the mouth
    # nor which prefix passed is sent as side information.
    forecasts = np.zeros((2, len(profiles), 2, 2, 12, 3))
    for k, row in enumerate(contacts):
        for h, p, sign in [(k, row[0], 1), (k + 1, row[1], -1)]:
            passed = (profiles[:, k, None] < np.array([1, 2])).astype(float)
            flip = (
                1
                + sign
                * attenuation[:, h, None, None, None]
                * np.stack([passed, passed - 1])[..., None]
                * np.array([1, -1])
            ) / 2
            forecasts += (
                flip[..., None, None] * P[:, h, p][:, None, None, None]
                + (1 - flip[..., None, None]) * P[:, h, OPP[p]][:, None, None, None]
            ) / 8
    np.testing.assert_allclose(forecasts.sum(-1), 1, atol=1e-12)
    return forecasts


def vectors(rows):
    # No port vectors, positions, arm list, order, price or evolution
    # operator as input. Only the counted three-valued answers.
    x = trit(rows)
    return (2 / TARGET) * (x[..., 0, :] - x[..., 1, :])


def squares(V):
    # Average of all four cross powers, corrected by the geometric
    # mean of two self powers. A receiver never uses a chart here.
    a = np.sum((V[:, None, :, None, :] - V[None, :, None, :, :]) ** 2, axis=-1).mean(
        axis=(-1, -2)
    )
    b = np.sqrt(np.maximum(np.diag(a), 0))
    return a - b[:, None] * b[None, :], a


def bearings(V):
    M = V.mean(axis=1)
    delta = np.linalg.norm(V[:, 0] - V[:, 1], axis=1) / 2
    return np.column_stack([M, delta])


def pose(z):
    # Each home fixes its frame with four shared noncoplanar sites only.
    # BC is the origin, AD the first directed axis.
    base = [4, 2, 5, 7]
    centered = z - z[base[0]]
    q, _ = np.linalg.qr(centered[base[1:]].T)
    q *= np.sign(np.diag(centered[base[1:]] @ q))
    return centered @ q


def identify(X, home, err):
    """Only the end name, ten anonymous pairs, error and the path grammar."""

    def norms(y):
        return np.linalg.norm(y, axis=-1)

    z = X.reshape(20, 12)
    close = norms(z[:, None] - z[None, :]) <= 2 * err
    groups, labels = np.unique(close, axis=0, return_inverse=True)
    if (
        len(groups) != 5
        or not np.all(groups.sum(axis=1) == 4)
        or not np.all(groups.sum(axis=0) == 1)
    ):
        raise ValueError("Endpoint repetitions unresolved")
    means = groups @ z / 4
    gap = norms(means[:, None] - means[None, :])
    possible = (gap <= 1 + 2 * err) & ~np.eye(5, dtype=bool)
    roots = np.where(norms(means) <= err)[0]
    if len(roots) != 1 or possible.sum() != 8:
        raise ValueError("No unique oriented path")
    chain = [int(roots[0])]
    for _ in range(4):
        avail = sorted(set(np.flatnonzero(possible[chain[-1]])) - set(chain))
        if len(avail) != 1:
            raise ValueError("No unique continuation")
        chain.append(int(avail[0]))
    if home == "E":
        chain.reverse()
    names = np.argsort(chain)[labels.reshape(10, 2)]
    if any(a == b for a, b in names):
        raise ValueError("Repeated endpoint")
    sites = [motion.born.SITES.index(tuple(sorted(pair))) for pair in names]
    if len(set(sites)) != 10:
        raise ValueError("Repeated pair")
    return (
        np.array(sites),
        means[chain],
        {
            "labels": [motion.NAMES[j] for j in sites],
            "least_separation": float(gap[~np.eye(5, dtype=bool)].min()),
            "nearest_excluded_edge": float(gap[gap > 1 + 2 * err].min()),
        },
    )


def alphabet():
    # Encode 20 times a port step as integer pairs (a,b) for a+b sqrt(5).
    # The split is from the prescribed icosahedral instrument alone.
    G = np.einsum("pij,qji->pq", AXES, AXES - AXES.conj()).real
    ga = np.where(abs(G) > 0.9, 5 * np.sign(G), 0).astype(int)
    gb = np.where(abs(G) < 0.9, np.sign(G), 0).astype(int)
    np.testing.assert_allclose((ga + gb * np.sqrt(5)) / 5, G, atol=1e-13, rtol=0)
    H = np.stack([ga, gb], axis=-1)
    code = np.unique((H[:, None] - H[None, :]).reshape(-1, 12, 2), axis=0)
    a, b = (code[:, None] - code[None, :])[np.triu_indices(len(code), 1)].transpose(
        2, 0, 1
    )
    assert 2236067**2 < 5 * 10**12 < 2236068**2
    r = (a * a + 5 * b * b).sum(axis=1)
    s = (2 * a * b).sum(axis=1)
    low = r * 10**6 + s * np.where(s > 0, 2236067, 2236068)
    assert np.all(low > 400 * 324**2)
    return code, code @ np.array([1, np.sqrt(5)]) / 20


def affine_test(steps):
    # No depth scale. First and third changes are identical. The first
    # two are independent, and their integer Gram entries imply that
    # the two anonymous windows of BC and AD can be distinguished.
    def inner(u, v):
        a, b = u.T
        c, d = v.T
        return [int((a * c + 5 * b * d).sum()), int((a * d + b * c).sum())]

    u, v, w, _ = steps
    np.testing.assert_array_equal(u, w)
    assert inner(u, u) == inner(v, v) == [400, 0] and inner(u, v) == [0, 80]
    return {
        "first_equals_third": True,
        "first_two_norms_squared": [1, 1],
        "first_two_dot": "sqrt(5)/5",
        "squared_width_contrast_AD_minus_BC": "1+sqrt(5)/5",
    }


def resolve(chain, err, primary):
    # Optional second inference, given the calibrated local alphabet.
    # Different port pairs can give exactly the same step.
    code, bank = alphabet()
    dist = np.linalg.norm(bank[:, None] - bank[None, :], axis=2)
    sep = float(dist[np.triu_indices(len(bank), 1)].min())
    diff = np.linalg.norm(np.diff(chain, axis=0)[:, None] - bank[None, :], axis=-1)
    if sep <= 4 * err + 1e-10 or diff.min(axis=1).max() > 2 * err + 1e-11:
        raise ValueError("Missing or ambiguous step")
    match = diff.argmin(axis=1)
    steps = bank[match]
    points = np.vstack([np.zeros(12), steps.cumsum(axis=0)])
    sites = points[np.asarray(motion.born.SITES)]
    b = bearings(sites)
    x = pose(b)
    np.testing.assert_allclose(
        squares(sites)[0], np.square(x[:, None] - x).sum(-1), atol=1e-10, rtol=0
    )
    w, v = x[np.array(motion.JOINT)].transpose(1, 0, 2)
    coords = np.array([w, v, w - v])
    return x, {
        "code_size": len(bank),
        "code_gap": sep,
        "largest_residual": float(diff.min(axis=1).max()),
        "steps": steps.tolist(),
        "integer_steps": code[match].tolist(),
        "affine_test": affine_test(code[match]),
        "positions": x.tolist(),
        "span_AE": float(np.linalg.norm(points[-1])),
        "centre_rank": int(np.linalg.matrix_rank(b[:, :-1] - b[0, :-1], tol=1e-10)),
        **(
            {
                "triples": motion.all_triples(coords)["all_triples"],
                "hit_test": motion.check_groups(coords),
            }
            if primary
            else {}
        ),
    }


def kinematics(x, err):
    # Only on the original guide. Reuse the separately recorded return
    # intervals and the placement sequence from the monitored experiment.
    rec = json.loads((HERE / "strand_clock.json").read_bytes())
    times = np.array(rec["consensus"][:4])
    gaps = times[1:] - times[:-1, ::-1]
    assert gaps.min() > 2.5
    w, v = x[np.array(motion.JOINT)[motion.WITNESS]].transpose(1, 0, 2)
    tracks = np.stack([w, v, w - v])
    increments = np.diff(tracks, axis=1)
    speeds = np.linalg.norm(increments, axis=-1)
    bounds = (
        speeds[..., None]
        + 2 * err * np.array([1, 1, 2])[:, None, None] * np.array([-1, 1])
    ) / gaps[None, :, ::-1]
    assert bounds.min() > 0
    return {
        "stops": [motion.name(i) for i in motion.WITNESS],
        "clock_intervals": times.tolist(),
        "gaps": gaps.tolist(),
        "W_V_relative": tracks.tolist(),
        "secants": (increments / gaps.mean(axis=1)[None, :, None]).tolist(),
        "speed_bounds": bounds.tolist(),
        "clock_failure": rec["simultaneous_failure_bound"],
    }


def local_bit():
    # One randomly scheduled terminal colour question on each copy.
    # Recompute the seven probabilities from the unmonitored dynamics.
    record = json.loads((HERE / "local_strands.json").read_bytes())
    n = 2**20
    rng = np.random.default_rng(SEED + 7)
    s, words, _, z = motion.apparatus()
    cycle = motion.unitary(s)
    rows = {}
    for h, i, home in zip(record["homes"], ENDS, PANEL, strict=True):
        assert h["home"] == home
        b = h["one_bit"]
        keys = np.array(b["tickets"])
        rates = np.array(
            [
                np.sum(
                    abs((np.linalg.matrix_power(cycle, t) @ z)[words[:, i] == 1]) ** 2
                )
                for t in record["scan"]
            ]
        )
        np.testing.assert_allclose(rates, h["local_marginals"], atol=1e-10, rtol=0)
        take = rng.multinomial(n, abs(keys) / b["mass"])
        yes = rng.binomial(take, rates)
        good = int(np.where(keys > 0, yes, take - yes).sum())
        lo = good / n - np.sqrt(np.log(2 / 0.001) / (2 * n))
        offset = b["intercept"] + keys[keys < 0].sum()
        score = (offset + b["mass"] * lo) / b["scale"] - 1e-9
        assert lo > b["plane_threshold"] and score > 2
        rows[home] = {
            "trials": n,
            "yes": good,
            "lower": float(lo),
            "threshold": b["plane_threshold"],
            "score_lower": float(score),
            "outside_lower": float((score - 2) / 3),
        }
    return rows


def positions(V, err, home):
    d, F = squares(V)
    x = bearings(V)
    np.testing.assert_allclose(d, np.square(x[:, None] - x).sum(-1), atol=1e-12)
    # Use three directions only after the test of directional rank.
    frame = pose(x)
    j = np.array(motion.JOINT)[motion.WITNESS].T
    tracks = np.concatenate([x[j], (x[j[0]] - x[j[1]])[None]])
    sv = np.linalg.svd(tracks[:, 1:] - tracks[:, :1], compute_uv=False)
    slack = 2 * np.sqrt(3) * err * np.array([1, 1, 2])
    assert np.all(sv[:, -1] > slack)
    origin = V[0 if home == "A" else 9]
    assert np.linalg.norm(origin, axis=1).min() <= err
    whole = float(np.linalg.norm(V[3], axis=1).max())
    return {
        "x": frame.tolist(),
        "D": d.tolist(),
        "min_singular": sv[:, -1].tolist(),
        "matrix_error": slack.tolist(),
        "first_vertical_range": float(np.sqrt(d[4, 2])),
        "first_centre_range": float(np.linalg.norm(x[4, :-1] - x[2, :-1])),
        "span_AE": whole,
        "span_AE_bounds": [whole - err, whole + err],
        "omitted_error": float(np.max(abs(d - F))),
        "det": float(np.linalg.det(frame[[2, 5, 7]])),
    }


def follow(home, panels, steps, err):
    """Decode fresh batches and private phase marks without a global date."""
    bank = np.vstack([np.zeros(12), np.cumsum(steps, axis=0)])
    if home == "E":
        bank -= bank[-1].copy()
    pairs = bank[np.array(motion.born.SITES)]
    D = squares(pairs)[0]
    refs = strand_range.A if home == "A" else strand_range.E
    x = strand_range.locate(D, refs)
    stamps = strand_clock.decode(panels["phase"], panels["angles"], panels["gap"])
    tags = sorted(stamps, key=lambda z: stamps[z]["interval"][0])
    times = np.array([stamps[tag]["interval"] for tag in tags])
    gaps = times[1:] - times[:-1, ::-1]
    if gaps.min() <= 0:
        raise ValueError("Clock overlap")
    vectors_read = vectors(np.array([panels["batches"][tag] for tag in tags]))
    dist = np.linalg.norm(vectors_read[..., None, :] - bank, axis=-1)
    if not np.all((dist <= err).sum(axis=-1) == 1):
        raise ValueError("Unresolved signal")
    sites = np.sort(dist.argmin(axis=-1), axis=-1)
    groups = []
    for stop in sites:
        if len(set(stop.ravel())) != 4:
            raise ValueError("Pairs overlap")
        groups.append([motion.born.SITES.index(tuple(j)) for j in stop])
    w, v = x[np.array(groups)].transpose(1, 0, 2)
    tracks = np.array([w, v, w - v])
    delta = np.diff(tracks, axis=1)
    return {
        "ordered_tags": tags,
        "clock_intervals": times.tolist(),
        "matched": [motion.name(motion.JOINT.index(tuple(t))) for t in groups],
        "x": x.tolist(),
        "positions": tracks.tolist(),
        "secants": (delta / gaps.mean(axis=1)[None, :, None]).tolist(),
        "speed_bounds": (
            np.linalg.norm(delta, axis=-1)[..., None] / gaps[None, :, ::-1]
        ).tolist(),
        "ranks": [int(np.linalg.matrix_rank(b, tol=1e-9)) for b in delta],
        "largest_endpoint_residual": float(dist.min(axis=-1).max()),
    }


def compare(a, b):
    # Only four shared positions enter the change of axes.
    x, y = np.array(a["x"]), np.array(b["x"])
    q, shift = strand_range.change(x, y)
    if a["matched"] != b["matched"]:
        raise ValueError("Unmatched placements")
    T, S = [np.array(t["clock_intervals"]) for t in (a, b)]
    lower = np.maximum(T[:, 0], S[:, 0])
    upper = np.minimum(T[:, 1], S[:, 1])
    if not np.all(upper >= lower):
        raise ValueError("Disjoint phase dates")
    t = (lower + upper) / 2
    va, vb = [
        np.diff(z["positions"], axis=1) / np.diff(t)[None, :, None] for z in (a, b)
    ]
    residual = float(np.linalg.norm(va @ q - vb, axis=-1).max())
    assert residual < 1e-11
    held = float(np.linalg.norm(x @ q + shift - y, axis=-1).max())
    assert held < 1e-11
    return {
        "rotation_or_reflection": q.tolist(),
        "shift": shift.tolist(),
        "position_residual": held,
        "common_intervals": np.column_stack([lower, upper]).tolist(),
        "common_clock_velocity_residual": residual,
        "separate_midpoint_velocity_difference": float(
            np.linalg.norm(np.array(a["secants"]) @ q - b["secants"], axis=-1).max()
        ),
    }


def projection_cover(steps, paths, p):
    # For any path containing the exchange, count two independent
    # centre displacements. No widths or dimensional scale enter.
    def dot(x, y):
        a, b = x[..., 0], x[..., 1]
        c, d = y[..., 0], y[..., 1]
        return np.stack([(a * c + 5 * b * d).sum(-1), (a * d + b * c).sum(-1)], axis=-1)

    def mul(x, y):
        a, b = x[..., 0], x[..., 1]
        c, d = y[..., 0], y[..., 1]
        return np.stack([a * c + 5 * b * d, a * d + b * c], axis=-1)

    points = np.concatenate([np.zeros((1, 12, 2), int), np.cumsum(steps, axis=0)])
    centres = points[np.array(motion.born.SITES)].sum(1)
    w, v = centres[np.array(motion.JOINT)[paths]].transpose(2, 0, 1, 3, 4)
    out = {}
    ok = np.any(paths == motion.SWAP, axis=1)
    out["exchange_paths"] = int(ok.sum())
    for label, z in zip(("W", "V", "relative"), (w, v, w - v), strict=True):
        x = z[:, 1:] - z[:, :1]
        # Integer products in Q(sqrt(5)), with a common denominator dropped.
        i, j = np.triu_indices(3, 1)
        a, b = x[:, i], x[:, j]
        ab = dot(a, b)
        det = mul(dot(a, a), dot(b, b)) - mul(ab, ab)
        ok &= np.any(det != 0, axis=(1, 2))
    out.update(all_three_paths=int(ok.sum()), probability=float(p[ok].sum()))
    return out


def histories(P, G, survey, contacts, flags, orient, err):
    rng = np.random.default_rng(SEED + 11)
    s, _, y, z = motion.apparatus()
    paths, p = motion.monitored(motion.unitary(s), y, z, [1, 1, 1])
    assert len(p) == 754
    draw = paths[rng.choice(len(p), p=p)]
    rec = json.loads((HERE / "strand_clock.json").read_bytes())
    answer = {}
    means = 0
    for name, path in [("unselected", draw), ("example", motion.WITNESS)]:
        wanted = np.array(motion.JOINT)[path].ravel()
        probs = anonymous(P, TARGET / G, contacts, flags[wanted])
        tape = counts(probs, rng)
        means += tape[..., 0].size
        assert np.max(abs(trit(tape) - (probs[..., 0] - probs[..., 1]))) < TOL
        results = {}
        for i, home in enumerate(PANEL):
            private = ("A_2", "E_3")[i]
            labels = list(map(str, rec["ordered_private_identifiers"][private][:4]))
            r = rec["panels"][private]
            t = tape[i][:, :, :, orient[home]]
            flip = rng.integers(0, 2, size=len(t)).astype(bool)
            t[flip] = t[flip, ::-1]
            t = t.reshape(4, 2, 2, 2, 12, 3)
            shuffled = rng.permutation(4)
            data = {
                "phase": {
                    "origin": r["origin"],
                    "records": {labels[j]: r["records"][labels[j]] for j in shuffled},
                },
                "batches": {labels[j]: t[j].tolist() for j in shuffled},
                "angles": rec["angles"],
                "gap": rec["gap"],
            }
            steps = survey[home]["calibrated"]["steps"]
            results[home] = dict(data=data, **follow(home, data, steps, err))
        comparison = compare(results["A"], results["E"])
        # Open the preparation only after independent receiver agreement.
        assert results["A"]["matched"] == [motion.name(i) for i in path]
        prob = p[np.all(paths == path, axis=1)].item()
        answer[name] = {
            "path_probability": prob,
            "receivers": results,
            "agreement": comparison,
        }
    checks = [
        projection_cover(survey[h]["calibrated"]["integer_steps"], paths, p)
        for h in PANEL
    ]
    assert checks[0] == checks[1]
    return answer, means, checks[0]


def make():
    src, _ = motion.born.archive()
    ctrl = transit_limits.control()
    assert transit_limits.compare(ctrl) == 120
    P, signal = trial()
    rng = np.random.default_rng(SEED)
    G, cal = blind_gains(P, rng)
    gainerr = np.sqrt(12) * TOL
    truth = np.array(signal["gains"])[-1]
    assert np.max(abs(G - truth)) < gainerr
    signed = trit(cal)[:, :, 0, 0] - trit(cal)[:, :, 1, 0]
    assert signed.min() > TARGET + 2 * TOL
    assert np.max(abs(signed - truth)) < 2 * TOL
    label_rng = np.random.default_rng(SEED + 2)
    err = np.sqrt(12) * 2 / TARGET * (2 * TOL + gainerr)
    flags, rates = records()
    arms = {}
    orient = {}
    means = cal[..., 0].size
    for case, guide in [("birth", src), ("changed", ctrl)]:
        perm = rng.permutation(10)
        probs = anonymous(P, TARGET / G, guide["contacts"], flags[perm])
        tape = counts(probs, rng)
        means += tape[..., 0].size
        assert np.max(abs(trit(tape) - (probs[..., 0] - probs[..., 1]))) < TOL
        order = rng.integers(0, 2, size=(2, 10))
        obs = {}
        keys = {}
        for i, home in enumerate(PANEL):
            t = tape[i].copy()
            t[order[i] == 1] = t[order[i] == 1, ::-1]
            shuffle = label_rng.permutation(10)
            local = CHOICE[label_rng.integers(60)]
            if case == "birth":
                orient[home] = local
            t = t[shuffle][:, :, :, local]
            keys[home] = perm[shuffle]
            X = vectors(t)
            ids, chain, identity = identify(X, home, err)
            Y = X[np.argsort(ids)]
            fixed, sub = resolve(chain, err, case == "birth")
            row = positions(Y, err, home)
            obs[home] = dict(**row, **identity, calibrated=sub, samples=t.tolist())
            if case == "birth":
                obs[home]["motion"] = kinematics(fixed, 0)
                obs[home]["motion"]["raw_speed_bounds"] = kinematics(bearings(Y), err)[
                    "speed_bounds"
                ]
        # Only after both independent reads, open registration.
        for h in PANEL:
            assert obs[h]["labels"] == [motion.NAMES[j] for j in keys[h]]
            assert (
                abs(
                    obs[h]["calibrated"]["span_AE"]
                    - transit_limits.pilot(guide)["span"]
                )
                < 1e-10
            )
        x, y = [np.array(obs[h]["x"]) for h in PANEL]
        a, b = [np.array(obs[h]["calibrated"]["positions"]) for h in PANEL]
        np.testing.assert_allclose(a, b, rtol=0, atol=1e-10)
        fixed_gap = float(np.linalg.norm(a - b, axis=-1).max())
        error = np.linalg.norm(x - y, axis=-1).max()
        d = np.array(obs["A"]["D"])
        assert np.max(abs(d - np.array(obs["E"]["D"]))) < 0.01
        result = {
            "guide": guide["guide"],
            "contacts": guide["contacts"],
            "case_keys": {h: k.tolist() for h, k in keys.items()},
            "calibrated_gap": fixed_gap,
            "readings": obs,
            "position_gap": float(error),
        }
        if case == "birth":
            reference = motion.bt.pilot_frame()
            check = np.square(reference[None] - reference[:, None]).sum(-1)
            np.testing.assert_allclose(
                check, np.square(a[:, None] - a).sum(-1), atol=1e-10, rtol=0
            )
            result.update(
                held_max_range_error=float(
                    np.max(abs(np.sqrt(np.maximum(d, 0)) - np.sqrt(check)))
                )
            )
            assert result["held_max_range_error"] < 2 * err
            # Keep the two targets out of each tetrahedral calibration.
            # These comparisons use raw counts and the earlier standards.
            result["disjoint_panels"] = {}
            for h in PANEL:
                f, s = [
                    np.asarray(obs[t]["D"])
                    for t in (PANEL if h == "A" else PANEL[::-1])
                ]
                test = range_panels.material(reference, f, s)
                assert test["agreement"]["relative_lower"] > 0.999
                assert test["reversed_order"]["lower"] < 0
                result["disjoint_panels"][h + "_first"] = test
            old = json.loads((HERE / "strand_range.json").read_bytes())
            assert old["labels"] == motion.NAMES
            for home in PANEL:
                remote = "E" if home == "A" else "A"
                target = (
                    np.array(old["charts"][remote]["squares"])
                    / old["squared_range_digits"]
                )
                r = obs[home]
                distances = np.sqrt(np.maximum(r["D"], 0))
                residual = np.abs(distances - np.sqrt(target))
                assert residual.max() < 2 * err + 2e-6
                fixed = np.array(r["calibrated"]["positions"])
                mismatch = np.max(
                    abs(np.square(fixed[:, None] - fixed).sum(-1) - target)
                )
                assert mismatch < 1e-8
                r["other_scalar_replay"] = {
                    "squares_compared": 45,
                    "raw_range_residual": float(residual.max()),
                    "calibrated_square_residual": float(mismatch),
                }
        arms[case] = result
    assert (
        arms["birth"]["readings"]["A"]["span_AE_bounds"][1]
        < arms["changed"]["readings"]["A"]["span_AE_bounds"][0]
    )
    tracks, extra, cover = histories(
        P, G, arms["birth"]["readings"], src["contacts"], flags, orient, err
    )
    means += extra
    failure = 2 * means * np.exp(-N * TOL * TOL / 2)
    return {
        "source": {
            k: src[k] for k in ["release", "run", "manifest_sha256", "seed", "guide"]
        },
        "inputs": {
            k: digest(HERE / k)
            for k in [
                "opening.json",
                "free_pair.json",
                "strand_motion.json",
                "strand_clock.json",
                "local_strands.json",
                "strand_range.json",
            ]
        },
        "scope": "2a to 2b. Fresh simulated v4 releases. One local feedback operation, free transport, no scalar pulse or measured time of flight as range. Stored cut flags and a common calibration.",
        "signal": signal,
        "rng_seed": SEED,
        "shots": N,
        "means": means,
        "allowance": TOL,
        "probability_failure": float(failure),
        "vector_error": float(err),
        "gains": G.tolist(),
        "min_signed_reference": float(signed.min()),
        "one_bit": local_bit(),
        "one_bit_failure": 0.001,
        "histories": tracks,
        "history_means": extra,
        "projection_cover": cover,
        "gain_counts": cal.tolist(),
        "min_site_rate": float(rates.min()),
        "trials": arms,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
