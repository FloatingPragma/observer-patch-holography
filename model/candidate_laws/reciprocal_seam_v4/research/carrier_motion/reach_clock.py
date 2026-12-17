"""Which local cuts can the receivers reconstruct between two modular returns?

learn() sees two terminal reports per trial. The propagation and layer
assignments enter only after it has returned all compatible cuts.
"""

import json
from itertools import combinations, product

import numpy as np
from scipy.linalg import expm

from . import pace_clock as p
from . import pace_track as track

c = p.c
MASKS = list(product((0, 1), repeat=6))
EDGES = range(6)


def encode(mask):
    return "".join(map(str, map(int, mask)))


def incidences(edges):
    return [(i, j) for i, j in combinations(EDGES, 2) if set(edges[i]) & set(edges[j])]


def invalid(codes, observed, mask):
    # Table lookup of every proper visitor code.
    weights = 2 ** np.arange(6)
    valid = np.zeros(64, dtype=bool)
    valid[codes @ weights] = True
    mixed = np.where(mask, codes[observed[:, 1:]], codes[observed[:, :-1]])
    return int((~valid[mixed @ weights]).sum())


def learn(edges, pairs):
    codes = track.signature(range(7), edges, 6)
    old, new = pairs.T
    precedes = []
    for i, j in incidences(edges):
        (center,) = set(edges[i]) & set(edges[j])
        found = []
        for a, b in ((i, j), (j, i)):
            (start,) = set(edges[a]) - {center}
            away = codes[:, b] != codes[center, b]
            n = int(sum(old == start))
            changed = int(sum((old == start) & away[new]))
            if changed:
                found.append((a, b, start, center, changed, n))
        if len(found) != 1:
            raise ValueError("Missing or inconsistent passage")
        precedes.append(found[0])
    passing = [m for m in MASKS if all(m[a] >= m[b] for a, b, *_ in precedes)]
    misses = {encode(m): invalid(codes, pairs, m) for m in MASKS}
    if any((misses[encode(m)] == 0) != (m in passing) for m in MASKS):
        raise ValueError("Contradictory mixed reports")
    # Positive integers give only candidate ranks, with no assigned duration.
    for size in range(1, 7):
        schedules = [
            s
            for s in product(range(1, size + 1), repeat=6)
            if all(s[a] < s[b] for a, b, *_ in precedes)
        ]
        if schedules:
            break
    return {
        "direct": precedes,
        "valid": passing,
        "bad_codes": misses,
        "schedules": schedules,
    }


def panels():
    tape = track.load("pace_logs")
    clock = track.load("dial_clock")
    names = tape["source"]["holders"]
    assert tape["source"] == clock["source"]
    results = []
    for team in tape["teams"]:
        words, report = track.decode(team, clock["reports"], names, tape["launch"])
        edges = sorted(
            tuple(sorted((names.index(a), names.index(b))))
            for a, b in report["contacts"]
        )
        inferred = learn(edges, words[:, :2])
        assert report["inferred_dates"] == list(track.DATES)
        codes = track.signature(range(7), edges, 6)
        more = {encode(m): invalid(codes, words[:, 1:], m) for m in MASKS}
        assert all(
            (v == 0) == (tuple(map(int, k)) in inferred["valid"])
            for k, v in more.items()
        )
        results.append((edges, inferred, more))
    assert results[0] == results[1]
    return tape["source"], *results[0]


def reconstruct(edges, mask, before, after):
    # Rows of terminal site probabilities give expectations of the six bits.
    bits = track.signature(range(7), edges, 6)
    answers = np.where(mask, after @ bits, before @ bits)
    C = np.column_stack([np.ones(7), bits])
    return np.column_stack([np.ones(len(answers)), answers]) @ np.linalg.inv(C)


def modular_return(U):
    clock = track.load("pace_clock")
    q = np.array(clock["delay"]["weights"])
    proposal = np.array(clock["example"]["proposed_detector"])
    hit = proposal * abs((U @ U)[:, 6]) ** 2
    seed = np.diag(hit / hit.sum())
    rho = np.zeros_like(U)
    for w in q / q.sum():
        rho += w * seed
        seed = U @ seed @ U.conj().T
    r, V = np.linalg.eigh(rho)
    return (V * np.exp(1j * clock["example"]["duration"] * np.log(r))) @ V.conj().T


def regroup(sector, idx, seq, candidates, U, fibre):
    """Alternative interleavings as controls, keeping the registered edges."""

    def propagate(assignment):
        prod = np.eye(len(U), dtype=complex)
        for step in range(1, max(assignment) + 1):
            active = [idx[j] for j, t in enumerate(assignment) if t == step]
            prod = expm(-1j * sector._generator(active)) @ prod
        return prod

    price = np.asarray(sector.fluxes, dtype=int)[:, idx] ** 2 / 108
    residuals = []
    for candidate in candidates:
        D = np.exp(1j * price @ (np.array(candidate) - seq))
        residuals.append(
            float(
                np.max(abs(propagate(candidate) - D[:, None] * U * D[None, :].conj()))
            )
        )
    assert max(residuals) < 1e-12
    wrong = list(seq)
    # Reverse 37 and 23, keeping a valid matching at every step.
    wrong[1], wrong[3] = wrong[3], wrong[1]
    z = propagate(wrong) @ fibre[:, 6]
    early = float(np.linalg.norm(fibre[:, :2].T @ z) ** 2)
    assert early < 1e-20
    return {
        "diagonal_errors": residuals,
        "reversed_order": wrong,
        "from_7_to_12": early,
    }


def disturbances(edges, seq, Q, first, layers, U, flags):
    """Compare a phase on a local contact with two endpoint phase settings.
    At no point is an intermediate charge measurement taken.
    """
    Y = first
    for gate in layers:
        Y = gate @ Y
    original = abs(U @ Y) ** 2 @ flags
    readings = []
    for h in range(7):
        incident = sorted((seq[e], e) for e in EDGES if h in edges[e])
        for stop, _ in incident[:-1]:
            earlier = np.zeros(7)
            later = np.zeros(7)
            for step, e in incident:
                side = Q[:, e] != Q[h, e]
                if step <= stop:
                    later += side
                else:
                    earlier += side
            # Suppress the physically irrelevant overall +i.
            start = np.exp(-0.5j * np.pi * (flags @ earlier))
            end = np.exp(-0.5j * np.pi * (flags @ later))
            proposed = abs(U @ (end * (U @ (start * first)))) ** 2 @ flags
            state = first
            for i, gate in enumerate(layers, 1):
                state = gate @ state
                if i == stop:
                    state = state * np.where(flags[:, h], 1j, 1)
            observed = abs(U @ state) ** 2 @ flags
            wrong = abs(U @ (Y * np.where(flags[:, h], 1j, 1))) ** 2 @ flags
            assert np.max(abs(proposed - observed)) < 1e-11
            readings.append(
                {
                    "holder": h + 1,
                    "after_contact": int(sum(t <= stop for t, _ in incident)),
                    "endpoint_prediction": proposed.tolist(),
                    "local_readout": observed.tolist(),
                    "moved_to_end": wrong.tolist(),
                }
            )
    return {
        "release": 19,
        "read": 21,
        "no_pulse": original.tolist(),
        "pulses": readings,
    }


def check(mounted=False):
    source, edges, plan, more = panels()
    meta, s, start, labels = c.w.apparatus(mounted)
    assert source == json.loads(json.dumps(meta))
    names = source["holders"]
    idx = [
        next(i for i, e in enumerate(s.edges) if set(e) == {names[a], names[b]})
        for a, b in edges
    ]
    flags = labels == 1
    fibre = flags / np.sqrt(20)
    Q = track.signature(range(7), edges, 6)
    observed = np.asarray(s.fluxes)[:, idx] != 0
    assert np.array_equal(observed, Q[flags.argmax(1)])
    layers = c.taps.native()
    U = c.taps.native_period()
    u = fibre.T @ U @ fibre
    assert np.max(abs(U @ fibre - fibre @ u)) < 1e-12
    seq = tuple(next(i + 1 for i, g in enumerate(s.layers) if e in g) for e in idx)
    assert seq == plan["schedules"][0]
    power = modular_return(u)
    C = np.column_stack([np.ones(7), Q])
    inv = np.linalg.inv(C)
    initial = np.stack([np.diag(x) for x in Q.T])
    advanced = power @ initial @ power.conj().T
    # Only terminal reading laws at the five anonymous visits in dial_clock.
    dial = track.load("dial_clock")
    held = np.array([r["held"][:5] for r in dial["reports"]]).T
    release = start.sum(axis=1) / np.sqrt(20)
    first = np.linalg.matrix_power(U, 19) @ release
    moving = np.column_stack([np.linalg.matrix_power(U, n) @ first for n in range(4)])
    pulled = [fibre]
    for gate in layers:
        pulled.append(gate @ pulled[-1])
    projectors = []
    paths = []
    for operator in pulled:
        frame = fibre.T @ operator
        projectors.append(np.array([np.outer(y.conj(), y) for y in frame]))
        paths.append(abs((frame @ (fibre.T @ moving)).T) ** 2)
    # Test the held early rates directly on the 140-dimensional observer copies.
    V = moving
    for step, gate in enumerate(layers, 1):
        V = gate @ V
        assert np.max(abs(abs(V.T) ** 2 @ flags - paths[step])) < 1e-12
    order = []
    for a, b, x, h, k, n in plan["direct"]:
        opposite = Q[:, b] != Q[h, b]
        crossing = float((abs(u[:, x]) ** 2)[opposite].sum())
        order.append(
            {
                "before": a,
                "after": b,
                "source": x + 1,
                "center": h + 1,
                "count": k,
                "trials": n,
                "rate": crossing,
            }
        )
        assert crossing > 0.12499
    allowed = {}
    for m in plan["valid"]:
        stops = [
            max([0, *[seq[e] for e in EDGES if m[e] and h in edges[e]]])
            for h in range(7)
        ]
        P = np.where(np.array(m)[:, None, None], advanced, initial)
        reconstructed = np.einsum(
            "kj,kab->jab", inv, np.concatenate([np.eye(7)[None], P])
        )
        native = np.array([projectors[t][h] for h, t in enumerate(stops)])
        prediction = reconstruct(edges, m, held[:-1], held[1:])
        direct = np.column_stack([paths[t][:, h] for h, t in enumerate(stops)])
        assert np.max(abs(direct.sum(axis=1) - 1)) < 1e-12
        error = float(np.max(np.linalg.norm(reconstructed - native, axis=(1, 2))))
        discrepancy = float(np.max(abs(direct - prediction)))
        assert error < 1e-7 and discrepancy < 1e-11
        separated = [x["rate"] for x in order if m[x["before"]] and not m[x["after"]]]
        if 0 < sum(m) < 6:
            assert separated
        allowed[encode(m)] = {
            "crossing_witness": max(separated, default=0),
            "modular_operator_error": error,
            "terminal_forecast_error": discrepancy,
            "forecast": prediction.tolist(),
            "held": direct.tolist(),
        }
    return {
        "source": source,
        "edges": [[a + 1, b + 1] for a, b in edges],
        "order": order,
        "scope": "Both parties independently read 4096 monitored histories. The local forecast uses separate unmonitored releases.",
        "trial_digest": track.digest(track.LOG),
        "ranks": plan["schedules"],
        "regroup": regroup(s, idx, seq, plan["schedules"], U, fibre),
        "pulses": disturbances(edges, seq, Q, first, layers, U, flags),
        "first_pair_rejections": plan["bad_codes"],
        "other_three_rejections": more,
        "cuts": allowed,
    }


if __name__ == "__main__":
    print(json.dumps(check(), indent=1, allow_nan=False))
