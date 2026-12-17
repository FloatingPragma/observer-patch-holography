"""An all-mode clock from unmonitored strict releases and one local letter."""

import json
from hashlib import sha256
from itertools import combinations
from math import pi

import numpy as np
from flint import acb_mat, arb, arb_mat, ctx
from scipy.linalg import polar
from scipy.optimize import linprog

from ....reciprocal_seam.electric import CHARGE_THIRDS
from ...openwave.row_26 import probe_rank
from . import birth_beat as beat
from . import born

N = 20
C = range(N)
COUNT = 2048
FIRST = 64
SCALE = 10**14
HORIZON = 16
LEVELS = (1, 4, 5)
LINKS = ((1,), (0, 2), (3,))
WORDS = "ABCDE"
PAIRS = list(combinations(C, 2))


def apparatus():
    source, record = born.archive()
    sector, words, flux, start, order = born.release(source)
    flags = np.c_[np.zeros(N), flux, np.zeros(N)]
    charges = np.diff(flags, axis=1).astype(int)
    assert np.array_equal(charges, np.array(CHARGE_THIRDS)[words])
    steps = [born.expm(-1j * sector._generator(g)) for g in sector.layers]
    assert tuple(tuple(sorted(order[list(g)])) for g in sector.layers) == LINKS
    U = steps[2] @ steps[1] @ steps[0]
    return source, record, sector, words, flags, start, steps, U


def terminal(U, start):
    x = np.linalg.matrix_power(U, FIRST) @ start
    series = []
    for _ in range(COUNT):
        series.append(abs(x) ** 2)
        x = U @ x
    return np.rint(np.array(series) * SCALE).astype(np.int64)


def recover(series, cal):
    w = np.array(cal["weights"])
    z = np.exp(1j * np.array(cal["lines"]))
    i, j = np.triu_indices(N, 1)
    f = (z[i] / z[j])[None, :] ** np.arange(FIRST, FIRST + len(series))[:, None]
    X = np.column_stack([np.ones(len(series)), 2 * f.real, -2 * f.imag])
    fitted, _, rank, s = np.linalg.lstsq(X, series / SCALE, rcond=None)
    if rank != 381:
        raise ValueError("Unresolved frequencies")
    V = []
    margin = 1.0
    for y in fitted.T:
        G = np.zeros((N, N), complex)
        G[i, j] = y[1:191] + 1j * y[191:]
        G += G.conj().T.copy()
        a = np.argmax(np.linalg.norm(G, axis=1))
        b, c = np.argsort(-abs(G[a]))[:2]
        margin = min(margin, float(abs(G[b, c])))
        if margin < 1e-6:
            raise ValueError("Hidden mode")
        r = np.sqrt((G[a, b] * G[c, a] / G[c, b]).real)
        x = G[:, a] / r
        x[a] = r
        V.append(x / np.sqrt(w))
    V = np.array(V)
    raw = float(np.linalg.norm(V.conj().T @ V - np.eye(N)))
    V, _ = polar(V)
    phi = np.angle(z / z[0])
    t = phi[1] / np.log(w[0] / w[1])
    return (
        V,
        w,
        phi,
        t,
        {
            "rank": int(rank),
            "condition": float(s[0] / s[-1]),
            "margin": margin,
            "unitarity": raw,
        },
    )


def comparisons(U, words):
    arrows = []
    proofs = []
    for l in (4, 5):
        current = []
        for i in range(3):
            scores = []
            for j, k in [(i, i + 2), (i + 2, i)]:
                a = np.flatnonzero(words[:, j] == l)
                b = np.flatnonzero(words[:, k] == l)
                P = abs(U[np.ix_(b, a)]) ** 2
                y, x = np.unravel_index(np.argmax(P), P.shape)
                scores.append((float(P[y, x]), int(b[y]), int(a[x])))
            win = int(scores[1] > scores[0])
            good, y, x = scores[win]
            bad = scores[1 - win][0]
            if good < 0.1249 or bad > 1e-12:
                raise ValueError("Unresolved direction")
            current.append((i + win, i + 1 - win))
            proofs.append([l, y, x, good, bad])
        arrows.append(current)
    assert arrows[0] == arrows[1]
    ideals = []
    for i in range(16):
        completed = {e for e in range(4) if i & (1 << e)}
        if all(j in completed or k not in completed for j, k in arrows[0]):
            ideals.append(sorted(completed))
    return {"link_precedence": arrows[0], "downsets": ideals, "witnesses": proofs}


def candidates(words):
    for h in range(5):
        for l in np.unique(words[:2, h]):
            yield 0, 0, h, int(l)
    reach = np.zeros(N, dtype=bool)
    reach[:2] = True
    assert np.array_equal(reach, (words[:, 1] >= 4) & (words[:, 2] >= 4))
    for n in range(1, HORIZON + 1):
        for m, links in enumerate(LINKS, 1):
            for k in links:
                flipped = words.copy()
                flipped[:, [k, k + 1]] = words[:, [k + 1, k]]
                changes = np.where(
                    np.all(words[:, None, :] == flipped[None, :, :], axis=2)
                )[1]
                reach |= reach[changes]
            for h in sorted({v for k in links for v in (k, k + 1)}):
                for l in np.unique(words[reach, h]):
                    yield n, m, h, int(l)


def intermediate(m, h):
    return int(any(h in (k, k + 1) for later in LINKS[m:] for k in later))


def at(U, F, m, h):
    done = {k + 1 for layer in LINKS[:m] for k in layer}

    def side(k):
        Q = np.diag(F[:, k])
        return U.conj().T @ Q @ U if k in done else Q

    return side(h + 1) - side(h)


def letter(A, l):
    val = CHARGE_THIRDS[l]
    M = np.eye(N)
    for v in (1, 0, -3):
        if v != val:
            M = M @ (A - v * np.eye(N)) / (val - v)
    return M


def modes(V, w, phi, F, keys):
    U = (V * np.exp(1j * phi)) @ V.conj().T
    cache = {}
    rows = []
    probs = []
    for n, m, h, l in keys:
        if (m, h, l) not in cache:
            cache[m, h, l] = V.conj().T @ letter(at(U, F, m, h), l) @ V
        x = cache[m, h, l] @ (np.sqrt(w) * np.exp(1j * phi * max(0, n - 1)))
        y = abs(x) ** 2
        probs.append(y.sum())
        rows.append(y / y.sum())
    return np.array(rows), np.array(probs)


def define(rows, r, keys, interior):
    end = 15 if interior else 16
    all_rows = np.array(
        [interior or not m or not intermediate(m, h) for n, m, h, l in keys]
    )
    now = np.flatnonzero(all_rows & [n <= end for n, m, h, l in keys])
    prev = np.flatnonzero(all_rows & [n < end for n, m, h, l in keys])
    solved = linprog(np.zeros(len(now)), A_eq=rows[now].T, b_eq=r)
    assert solved.success
    active = now[solved.x > 1e-10]
    assert len(active) == N
    witness = linprog(
        np.r_[np.zeros(N), -1],
        A_ub=np.column_stack([r - rows[prev], np.ones(len(prev))]),
        b_ub=np.zeros(len(prev)),
        bounds=(-1, 1),
    )
    assert witness.success and witness.x[-1] > 1e-6
    return active, prev, witness.x[:-1]


def get():
    a = apparatus()
    _source, _record, _sector, words, F, start, _steps, U = a
    cal = beat.make()["panels"][0]["calibration"]
    series = terminal(U, start)
    V, w, phi, t, fit = recover(series, cal)
    keys = list(candidates(words))
    rows, probs = modes(V, w, phi, F, keys)
    r = np.exp(-phi / t)
    r /= r.sum()
    return a, series, V, w, phi, t, fit, keys, rows, probs, r


def exact(a, keys, witnesses):
    """Enclose the signed birth and the post-selected mode populations."""
    _, _, sector, words, _, start, _, _ = a
    layers = []
    for wait, parts in probe_rank.updates(sector):
        g = acb_mat([[s * int(i == j) for j in C] for i, s in enumerate(wait)])
        for gate in parts:
            g = acb_mat(
                [
                    [x * g[i, j] + y * g[m, j] for j in C]
                    for i, (m, x, y) in enumerate(gate)
                ]
            )
        layers.append(g)
    u = layers[2] * layers[1] * layers[0]
    for _, y, x, _, _ in witnesses:
        assert abs(u[y, x]) ** 2 > arb(".1249")
    z, V = u.eig(right=True)
    v = acb_mat([[arb(int(np.sign(a.real))) / arb(2).sqrt()] for a in start])
    norm = [sum(abs(V[h, i]) ** 2 for h in C) for i in C]
    W = V.conjugate().transpose()
    launch = W * v
    weights = [abs(launch[j, 0]) ** 2 / norm[j] for j in C]
    ix = sorted(C, key=weights.__getitem__, reverse=True)
    w = [weights[i] for i in ix]
    assert all(w[i] > w[j] > 0 for i, j in PAIRS)
    phi = [(z[j] / z[ix[0]]).arg() for j in ix]
    freqs = sorted((phi[i] - phi[j]).cos().acos() for i, j in PAIRS)
    assert all(
        b - a > arb(".00018")
        for a, b in zip([arb(0), *freqs], [*freqs, arb.pi()], strict=True)
    )
    assert all(abs(V[i, j]) > 0 for i in C for j in C)
    t = phi[1] / (w[0] / w[1]).log()
    y = [(-theta / t).exp() for theta in phi]
    r = [b / sum(y) for b in y]
    saved = {(0, 0): v}
    for n in range(1, HORIZON + 1):
        for m, g in enumerate(layers, 1):
            v = g * v
            saved[n, m] = v
    flight = sum(abs(saved[1, 3][i, 0]) ** 2 for i in C if words[i, 4] == 4)
    assert arb("0.1272") < flight < arb("0.127201")
    tails = [
        acb_mat(np.eye(N, dtype=int).tolist()),
        layers[2] * layers[1],
        layers[2],
        acb_mat(np.eye(N, dtype=int).tolist()),
    ]
    coeff = [W * g for g in tails]
    rows = []
    rates = []
    for n, m, h, l in keys:
        x = saved[n, m]
        take = np.flatnonzero(words[:, h] == l).tolist()
        mass = sum(abs(x[k, 0]) ** 2 for k in take)
        assert mass > arb(".02")
        rows.append(
            [
                abs(sum(coeff[m][j, k] * x[k, 0] for k in take)) ** 2 / (mass * norm[j])
                for j in ix
            ]
        )
        rates.append(mass)
    return rows, r, t, phi, rates


def wait_schedule(phi):
    q = np.array([1.0])
    for i, j in PAIRS:
        f = abs(np.angle(np.exp(1j * (phi[i] - phi[j]))))
        m = int(np.ceil(pi / (2 * f)))
        s = np.zeros(2 * m + 1)
        s[0] = s[-1] = 1
        s[m] = -2 * np.cos(f * m)
        assert s[m] > 0
        q = np.convolve(q, s / s.sum())
    return q / q.sum()


def verify_wait(phi, q):
    diffs = []
    for i, j in PAIRS:
        f = (phi[i] - phi[j]).cos().acos()
        m = int(np.ceil(pi / (2 * float(f))))
        assert 2 * f * m >= arb.pi() > 2 * f * (m - 1)
        a = -2 * (f * m).cos()
        assert a > 0
        diffs.append((m, 1 / (2 + a), a / (2 + a)))
    true = [arb(1)]
    for m, a, b in diffs:
        nxt = [arb(0) for _ in range(len(true) + 2 * m)]
        for i, x in enumerate(true):
            nxt[i] += a * x
            nxt[i + m] += b * x
            nxt[i + 2 * m] += a * x
        true = nxt
    assert len(true) == len(q)
    err = sum(abs(x - arb(float(y))) for x, y in zip(true, q, strict=True))
    return float(err.upper())


def mixture(rows, probs, keys, r, full, truth):
    sel, prev, dual = define(rows, r, keys, full)
    target = np.linalg.solve(rows[sel].T, r)
    proposal = target / probs[sel]
    proposal /= proposal.sum()
    Y, Z, _, _, rates = truth
    solution = arb_mat([Y[i] for i in sel]).transpose().solve(arb_mat([[x] for x in Z]))
    floor = min(solution[k, 0].lower() for k in C)
    assert floor > arb(".001")
    # Separation uses the whole earlier record class, including launch.
    margin = min(
        sum(
            arb(float(a)) * (b - c) for a, b, c in zip(dual, Y[j], Z, strict=True)
        ).lower()
        for j in prev
    )
    assert margin > arb(".00004")
    raw = [rates[j] * arb(float(proposal[h])) for h, j in enumerate(sel)]
    error = sum(abs(solution[i, 0] - raw[i] / sum(raw)) for i in C)
    return {
        "choice": [list(keys[i]) for i in sel],
        "detector_probabilities": proposal.tolist(),
        "acceptance": float(sum(raw)),
        "accepted_minimum": float(floor),
        "accepted_error_l1": float(error.upper()),
        "earlier_count": len(prev),
        "separation": float(margin),
        "dual": dual.tolist(),
    }


def delivered(a, recipe, q):
    _, _, _, words, _, start, steps, U = a
    states = []
    for n, m, h, l in recipe["choice"]:
        v = np.linalg.matrix_power(U, max(n - 1, 0)) @ start
        for step in steps[:m]:
            v = step @ v
        v = v * (words[:, h] == l)
        if m:
            for step in steps[m:]:
                v = step @ v
        states.append(v)
    states = np.array(states).T
    seed = (states * np.array(recipe["detector_probabilities"])) @ states.conj().T
    seed /= np.trace(seed).real
    rho = np.zeros_like(seed)
    for prob in q:
        rho += prob * seed
        seed = U @ seed @ U.conj().T
    return rho


def forecast(V, w, t, r, F, order):
    # Predict the archive in a basis fixed by terminal probabilities alone.
    U = (V * r ** (-1j * t)) @ V.conj().T
    seed = V @ np.sqrt(w)
    initial = np.outer(seed, seed.conj())
    branches = {
        "birth": initial,
        "marked_order": np.diag(abs(seed) ** 2),
        "watched_sites": initial,
    }
    output = []
    for step in range(13):
        n, m = divmod(step, 3)
        cycle = np.linalg.matrix_power(U, n)
        sites = [
            [cycle.conj().T @ letter(at(U, F, m, h), l) @ cycle for h in range(5)]
            for l in (4, 5)
        ]
        projectors = {(i, j): sites[0][i] @ sites[1][j] for i, j in order}
        blind = [
            projectors[i, j] + projectors[j, i] for i, j in combinations(range(5), 2)
        ]
        output.append(
            {
                k: [float(np.trace(v @ proj).real) for proj in projectors.values()]
                for k, v in branches.items()
            }
        )
        branches["watched_sites"] = sum(
            P @ branches["watched_sites"] @ P.conj().T for P in blind
        )
    return output


def trial():
    a, series, V, w, phi, t, fit, keys, rows, probs, r = get()
    source, record, _s, words, F, _, _, U = a
    q = wait_schedule(phi)
    timing = comparisons((V * r ** (-1j * t)) @ V.conj().T, words)
    assert timing["link_precedence"] == [(1, 0), (1, 2), (2, 3)]
    recipes = []
    with ctx.workprec(145):
        truth = exact(a, keys, timing["witnesses"])
        assert abs(arb(float(t)) - truth[2]) < arb("1e-10")
        assert min(truth[1]) > arb(".0184")
        wait_error = verify_wait(truth[3], q)
        assert wait_error < 1e-9
        for full in (False, True):
            recipe = mixture(rows, probs, keys, r, full, truth)
            G = delivered(a, recipe, q)
            y, Y = np.linalg.eigh(G)
            X = (Y * y ** (1j * t)) @ Y.conj().T @ U
            recipe["modular_residual"] = float(
                np.linalg.norm(X - X[0, 0] * np.eye(20), 2)
            )
            assert recipe["modular_residual"] < 1e-7
            assert recipe["accepted_error_l1"] < 1e-7
            recipes.append(recipe)
    order = list(map(tuple, record["upper_lower"]))
    predicted = forecast(V, w, t, r, F, order)
    addresses = [
        int(np.flatnonzero((words[:, i] == 4) & (words[:, j] == 5))[0])
        for i, j in order
    ]
    opposite = np.array(
        [
            abs(V[addresses] @ (np.sqrt(w) * w ** (-1j * t * n))) ** 2
            for n in range(1, 5)
        ]
    )

    def readings(frames, k):
        return np.array([v[k] for v in frames])

    discrepancies = {}
    for key in predicted[0]:
        actual = np.array([v[key]["flux"] for v in record["stops"]])
        noise = abs(readings(predicted, key) - actual)
        discrepancies[key] = {
            "maximum": float(noise.max()),
            "interior": float(noise[np.arange(13) % 3 != 0].max()),
        }
        assert noise.max() < 1e-6
    free = readings(predicted, "birth")
    watched = readings(predicted, "watched_sites")
    measured = np.array([m["birth"]["flux"] for m in record["stops"]])
    return {
        "source": {
            k: source[k]
            for k in ("guide", "release", "manifest_sha256", "run", "seed", "contacts")
        },
        "scope": "Strict birth. Calculated probabilities on unmonitored copies. One local letter selection only on calibration copies. Principal relative phases with calibrated orientation.",
        "archive_checks": {
            "opening": record["opening_sha256"],
            "collider": beat.digest(beat.HERE / "free_pair.json"),
            "phase": beat.digest(beat.INPUT),
        },
        "terminal": {
            "first": FIRST,
            "length": COUNT,
            "resolution": 1 / SCALE,
            "digest": sha256(series.astype("<i8").tobytes()).hexdigest(),
            "labels": words.tolist(),
        },
        "fit": fit,
        "causal": timing,
        "phase": phi.tolist(),
        "duration": float(t),
        "weights": w.tolist(),
        "clock_reference": r.tolist(),
        "maximum_additional_delay": len(q) - 1,
        "wait_error_l1": wait_error,
        "terminal_selection": recipes[0],
        "contact_selection": recipes[1],
        "order": order,
        "discrepancies": discrepancies,
        "sharp_vs_free": float(np.max(abs(free - readings(predicted, "marked_order")))),
        "watched_vs_free": float(np.max(abs(free - watched))),
        "early_free": measured.tolist(),
        "other_reference_free": opposite.tolist(),
        "unchanged_reference_error": float(np.max(abs(opposite - measured[3::3]))),
        "forecast": predicted,
    }


if __name__ == "__main__":
    print(json.dumps(trial(), indent=1, allow_nan=False))
