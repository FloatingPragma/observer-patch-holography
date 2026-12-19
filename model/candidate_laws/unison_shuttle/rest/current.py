"""Follow both signs between the selected rests. Score their next opening flux."""

import json
import numpy as np
from scipy.spatial.distance import pdist
from scipy.stats import chi2, norm

from ...unison.round_screen.geometry import chart
from .. import records
from ..current.read import layers
from ..cycles import paths, prices
from .read import HERE, ROOT, PIN

RADIUS = 1 / 32
SIGNS = ("plus", "minus")
TESTS = ("fixed", "delayed", "motion", *SIGNS)
ALPHA = 0.01 / (6 * 33)
LIMIT = float(norm.isf(ALPHA / 2))


def window(info, slots):
    """Select the same window from the paths, with no meter readings."""
    mesh, left, right, u, v, x = paths.arrangements(info, slots)
    delta = x - u
    n = mesh.n
    q0 = np.array(info["initial_loads"]) - 1
    q = np.vstack([q0, np.zeros((len(delta), n), int)])
    D = np.zeros((n, len(mesh.pair)), int)
    D[mesh.pair[:, 0], np.arange(len(mesh.pair))] = 1
    D[mesh.pair[:, 1], np.arange(len(mesh.pair))] = -1
    q[1:] = q0 + np.cumsum(delta @ D.T, axis=0)
    if q[-1].any() or q.sum(axis=1).any() or np.any(abs(q) > 1):
        raise ValueError("unexpected charge count")
    active = delta != 0
    first = (active & (left == 0) & (right == 0)).any(axis=1)
    last = (active & (left == 2) & (right == 2)).any(axis=1)
    cuts = [t for t in range(1, len(delta)) if not first[t] and not last[t - 1]]
    pairs = (q == 1).sum(1)
    if np.any(np.diff(pairs) > 0):
        raise ValueError("pair addition")
    moves = np.r_[0, np.cumsum(active.sum(1))]
    options = [
        (-int(moves[j] - moves[i]), i, j)
        for i in cuts
        for j in cuts
        if j > i and moves[i] < moves[j] and pairs[i] == pairs[j] > 0
    ]
    if not options:
        return None
    count, i, j = min(options)
    if pairs[i] != 1:
        raise ValueError("expected a single pair")
    return (
        dict(i=i, j=j, moves=-count),
        q0,
        q[i : j + 1],
        D,
        mesh,
        (left[i:j], right[i:j], u[i:j], v[i:j], x[i:j]),
    )


def trace(span, q, mesh, words):
    left, right, u, v, x = words
    a, b = mesh.pair.T
    signed = (1, -1)
    cuts = [np.argmax(q * s, axis=1) for s in signed]
    positions = np.array([row[0] for row in cuts])
    paths_out = [[], []]
    counts = []
    state = q[0].copy()
    for t in range(len(u)):
        order = layers(mesh, left[t], right[t])
        counts.append(len(order))
        for k, ids in enumerate(order, 1):
            low, high = a[ids], b[ids]
            if not (
                np.array_equal(state[low] + 1, u[t, ids])
                and np.array_equal(state[high] + 1, v[t, ids])
            ):
                raise ValueError("bad incoming charge")
            used = ids[x[t, ids] != u[t, ids]]
            for e in used:
                src, dst = (a[e], b[e]) if state[a[e]] else (b[e], a[e])
                s = signed.index(state[src])
                if (
                    positions[s] != src
                    or state[dst]
                    or (t == 0 and k == 1)
                    or (t + 1 == len(u) and k == counts[-1])
                ):
                    raise ValueError("bad transfer or rest")
                state[src], state[dst] = 0, state[src]
                positions[s] = dst
                paths_out[s].append([span["i"] + t + 1, k, int(dst)])
            if not (
                np.array_equal(state[low] + 1, x[t, ids])
                and np.array_equal(state[high] + 1, u[t, ids] + v[t, ids] - x[t, ids])
            ):
                raise ValueError("bad outgoing charge")
        np.testing.assert_array_equal(state, q[t + 1])
    assert sum(map(len, paths_out)) == span["moves"]
    return counts, cuts, paths_out


def embed(info, span, count, cuts, events):
    screen = chart(info["faces"])
    n = screen.xyz[info["faces"]].sum(1)
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    result = dict(layers=count, minimum_chord=float(pdist(n).min()))
    for name, pos, steps in zip(SIGNS, cuts, events, strict=True):
        visits = np.array([pos[0]] + [e[2] for e in steps], int)
        xyz = RADIUS * n[visits]
        distance = np.linalg.norm(np.diff(xyz, axis=0), axis=1)
        speed = distance * [count[t - span["i"] - 1] for t, _, _ in steps]
        if np.any(speed >= 1):
            raise ValueError("transfer too fast")
        result[name] = dict(
            cuts=pos.tolist(),
            arrivals=steps,
            visits=np.bincount(visits, minlength=len(n)).tolist(),
            positions=int(len(set(visits))),
            moves=len(steps),
            rank=int(np.linalg.matrix_rank(xyz - xyz[0], tol=1.0e-11)),
            distance=float(distance.sum()),
            peak=float(speed.max(initial=0.0)),
        )
    # Extra kinematic checks. Minimize the squared separation over each
    # simultaneous pair of straight segments. Both hands on a used edge
    # move, and only hands ending this write at changed homes can be read.
    trips = [{(t, k): h for t, k, h in steps} for steps in events]
    old = np.array([pos[0] for pos in cuts])
    minimum = np.inf
    squared = 0.0
    reads = 0
    for t, steps in enumerate(count, span["i"] + 1):
        losses = np.zeros(len(n))
        touched = np.zeros(len(n), bool)
        for k in range(1, steps + 1):
            new = np.array([trips[s].get((t, k), old[s]) for s in range(2)])
            a = n[old[0]] - n[old[1]]
            b = n[new[0]] - n[new[1]] - a
            x = np.clip(-(a @ b) / (b @ b), 0, 1) if b @ b else 0.0
            minimum = min(minimum, np.linalg.norm(a + x * b))
            for src, dst in zip(old, new, strict=True):
                if src == dst:
                    continue
                touched[[src, dst]] = True
                d = RADIUS * np.linalg.norm(n[src] - n[dst])
                delta = 1 / steps - np.sqrt(1 / steps**2 - d * d)
                losses[src], losses[dst] = losses[dst] + delta, losses[src] + delta
            old = new
        assert np.array_equal(losses > 0, touched)
        assert all(old[s] == cuts[s][t - span["i"]] for s in range(2))
        squared += losses @ losses
        reads += int(touched.sum())
    assert minimum > 0.01
    result.update(
        pair_gap=float(minimum),
        moved_hands=reads,
        hand_bound=float(0.7 * np.sqrt(squared)),
    )
    return result


def remove_other(target, other):
    """Remove a fixed spatial pattern plus a free other-track amplitude per cut."""
    # The Gram matrix of time-centred one-cut nuisance columns is diagonal
    # minus a scaled Gram of the rows. Use a minimum-norm solution at ties.
    centered = target - target.mean(0)
    G = other @ other.T
    normal = np.diag(G.diagonal()) - G / len(G)
    beta = np.linalg.lstsq(normal, (centered * other).sum(1), rcond=1.0e-11)[0]
    fit = beta[:, None] * other
    residual = centered - fit + fit.mean(0)
    np.testing.assert_allclose(residual.sum(0), 0, atol=1.0e-10)
    np.testing.assert_allclose((residual * other).sum(1), 0, atol=1.0e-10)
    return residual


def statistics(D, q0, q, opening):
    """All 79 observable coordinates. Time remains indexed by local write cuts."""
    values, basis = np.linalg.eigh(3.0 * (D @ D.T))
    assert abs(values[0]) < 1.0e-10 and min(values[1:]) > 0
    W = basis[:, 1:] / np.sqrt(values[1:])
    Y = (opening @ D.T + q0) @ W
    X = q @ W
    P = (q == 1) @ W
    M = -1.0 * (q == -1) @ W
    residual = Y - X
    contrasts = dict(
        fixed=X - X[0],
        delayed=X - X[np.maximum(0, np.arange(len(q)) - 1)],
        motion=X - X.mean(0),
        plus=remove_other(P, M),
        minus=remove_other(M, P),
    )
    stats = dict(dof=int(residual.size), residual=float((residual**2).sum()))
    for name, A in contrasts.items():
        information = float((A * A).sum())
        if information < 1.0e-18:
            stats[name] = [0.0, 0.0, 0.0]
            continue
        score = information + float((A * residual).sum())
        stats[name] = [information, score, float(abs(A @ W.T).sum())]
    return stats


def summarize(stats):
    n = sum(row["dof"] for row in stats)
    r = sum(row["residual"] for row in stats)
    p = 2 * min(chi2.cdf(r, n), chi2.sf(r, n))
    result = dict(dof=n, residual=r, two_sided=float(p), fit_rejected=bool(p < ALPHA))
    for name in TESTS:
        prec, score, weight = np.sum([row[name] for row in stats], axis=0)
        if not prec:
            result[name] = None
            continue
        z = score / np.sqrt(prec)
        result[name] = dict(
            gain=float(score / prec),
            se=float(1 / np.sqrt(prec)),
            z=float(z),
            resolved=bool(z > LIMIT),
            advantage=float(score - prec / 2),
            expected=float(prec / 2),
        )
        if name == "motion":
            result[name]["flux_lower"] = float((score - LIMIT * np.sqrt(prec)) / weight)
    return result


def run():
    digest = records.booking.digest
    assert digest(ROOT / "manifest.json") == PIN
    baseline = json.loads((HERE / "result.json").read_bytes())
    assert baseline["manifest"] == PIN
    cases = {}
    all_stats = []
    for key, info, tape in records.cases(ROOT):
        selected = window(info, tape["lab"])
        previous = baseline["cases"][key]["selected"]
        if selected is None:
            assert previous is None
            cases[key] = None
            continue
        span, q0, q, D, mesh, words = selected
        assert previous["pairs"] == 1 and all(previous[k] == v for k, v in span.items())
        count, cuts, events = trace(span, q, mesh, words)
        geo = embed(info, span, count, cuts, events)
        # The calibrated joint work estimator uses only ring components
        # of opening errors. Their covariance with D times these errors vanishes.
        assert np.max(abs(D @ prices.kick_matrix(mesh))) < 1.0e-11
        means = (tape["lo"] + tape["hi"]) / 2
        held = means[span["i"] : span["j"] + 1]
        assert len(held) == len(q)
        raw = statistics(D, q0, q, held)
        cases[key] = dict(**span, **geo, flux=summarize([raw]))
        all_stats.append(raw)
    rows = [r for r in cases.values() if r]

    def resolved(row, k):
        return row["flux"][k] is not None and row["flux"][k]["resolved"]

    # Supplemental overlap check after inspecting both analyses. Include
    # the two individual joint-work prices at every opening in this family.
    level = 0.01 / (6 * 33 + 2 * 32)
    cutoff = float(norm.isf(level / 2))
    linked = {}
    for key, r in cases.items():
        if not r:
            continue
        rest = baseline["cases"][key]["selected"]
        lower = {
            k: rest[k]["joint"]["value"] - cutoff * rest[k]["joint"]["se"]
            for k in ("first", "mid")
        }
        if min(lower.values()) > 0 and all(
            r["flux"][k] and r["flux"][k]["z"] > cutoff for k in TESTS
        ):
            linked[key] = lower
    return dict(
        joint_check=dict(threshold=cutoff, cases=linked),
        manifest=PIN,
        receipts=digest(ROOT / "receipts.json"),
        selection=digest(HERE / "result.json"),
        radius=RADIUS,
        level=ALPHA,
        threshold=LIMIT,
        starts=len(cases),
        windows=len(rows),
        cuts=sum(r["j"] - r["i"] + 1 for r in rows),
        transfers=sum(r["moves"] for r in rows),
        resolved={k: sum(resolved(r, k) for r in rows) for k in TESTS},
        both=sum(all(resolved(r, k) for k in SIGNS) for r in rows),
        pooled=summarize(all_stats),
        cases=cases,
    )


if __name__ == "__main__":
    result = run()
    (HERE / "current.json").write_text(
        json.dumps(result, allow_nan=False, indent=1) + "\n"
    )
    print({k: v for k, v in result.items() if k != "cases"})
