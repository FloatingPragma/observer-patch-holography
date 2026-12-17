"""Read unlabeled four-visit histories from signed moments on the angular screen."""

import json
from collections import Counter
from itertools import product
from math import log, sqrt

import numpy as np
import sympy as sy

from .rail_motion import read, secant
from .registration import HERE, digest

FIT = [0, 1, 4, 6]
C = 1 / sqrt(5)
SITES = "GABCDEHJKLF"
RISK = 0.0005


def unpack(moments):
    # Newton identities first. A floating root is accepted only after all
    # four power sums have been verified in unbounded integer arithmetic.
    poly = [1]
    for i in range(1, 5):
        v = -sum(poly[i - j] * moments[j - 1] for j in range(1, i + 1))
        if v % i:
            raise ValueError("Inconsistent moments")
        poly.append(v // i)
    roots = np.roots(poly)
    trial = sorted(round(float(z.real)) for z in roots)
    if [sum(t**j for t in trial) for j in range(1, 5)] == moments:
        return trial
    x = sy.Symbol("x")
    exact = sy.Poly.from_list(poly, x).ground_roots()
    if sum(exact.values()) != 4 or any(not v.is_integer for v in exact):
        raise ValueError("No four integer shifts")
    return sorted(int(z) for z, r in exact.items() for _ in range(r))


def rays(name):
    # Local calibration by the registered 12-by-12 trit Gram alone.
    # No graph or site data are needed to recover the signals.
    from .flight import spectrum

    V = spectrum()
    G = np.einsum("pij,qji->pq", V, V - V.conj()).real
    z = -G[:, 8] if name == "P" else G[:, 10]
    M = np.c_[
        (G[:, 2] + G[:, 3]) / sqrt(2 * (1 + C)),
        (G[:, 2] - G[:, 3] - 2 * C * z) / (1 - C),
        z,
    ]
    np.testing.assert_allclose(M @ M.T, G, atol=1e-13)
    return np.c_[np.ones(12), -M]


def peak(packet, pairs, den, held=False):
    if held:
        return np.array([unpack(row) for row in packet[4:]]) / den
    out = np.zeros((8, 4))
    for (plus, minus), (a, b) in zip(pairs, packet[:4], strict=True):
        for i, sign in [(plus, 1), (minus, -1)]:
            m = [x + sign * y for x, y in zip(a, b, strict=True)]
            if any(u % 2 for u in m):
                raise ValueError("Invalid sum and difference")
            out[i] = unpack([u // 2 for u in m])
    return out / den


def candidates(proj, rows, tol):
    # Four independent reference directions. Any true solution uses every
    # measured peak exactly once in each direction, in an unknown order.
    T = np.linalg.inv(rows[FIT])
    bound = tol * (1 + abs(rows @ T).sum(axis=1)) + 1e-11
    nodes = np.array(list(product(range(4), repeat=4)))
    guesses = proj[FIT, nodes] @ T.T
    residual = np.min(abs((guesses @ rows.T)[:, :, None] - proj[None, :, :]), axis=2)
    weights = np.max(residual / bound[None, :], axis=1)
    ok = nodes[weights <= 1]
    matches = []
    for visit in product(*[list(ok[ok[:, 0] == i]) for i in range(4)]):
        ix = np.array(visit)
        if not np.all(np.sort(ix, axis=0) == np.arange(4)[:, None]):
            continue
        solution = proj[FIT, ix] @ T.T
        if np.all(abs(np.sort(rows @ solution.T, axis=1) - proj) <= bound[:, None]):
            matches.append(solution[solution[:, 0].argsort()])
    if not matches:
        raise ValueError("No compatible matching")
    return np.array(matches), len(ok)


def inverse(raw):
    # Bound recovered event components against the actual displayed times.
    size = sum(len(group) for group in raw["panels"].values()) * 4 * 12
    tol = (
        10 * sqrt(2 * log(2 * size / RISK) / raw["repeats"]) + 0.5 / raw["grid"] + 1e-9
    )
    out = {}
    for name, source in raw["panels"].items():
        rows = rays(name)
        error = tol * abs(np.linalg.inv(rows[FIT])).sum(axis=1) + 1e-11
        visits = []
        n = Counter()
        for packet in source:
            obs = peak(packet, raw["pairs"], raw["grid"])
            matches, k = candidates(obs, rows[:8], tol)
            n[(k, len(matches))] += 1
            visits.append(matches)
        out[name] = (visits, n, error)
    return tol, out


def resolve(raw, partial, tol):
    output = {}
    for name, (candidates_, summary, e) in partial.items():
        M = rays(name)
        rad = float(np.linalg.norm(e[1:]))
        X = []
        closest = 1e10
        reserved = []
        for packet, Y in zip(raw["panels"][name], candidates_, strict=True):
            extra = peak(packet, raw["pairs"], raw["grid"], held=True)
            D = M[8:10]
            discrepancy = abs(np.sort(Y @ D.T, axis=1).transpose(0, 2, 1) - extra[:2])
            risk = tol + abs(D) @ e
            ratio = np.max(discrepancy / risk[:, None], axis=(1, 2))
            ok = np.flatnonzero(ratio <= 1)
            if len(ok) != 1:
                raise ValueError("The event correspondence was not resolved")
            i = int(ok[0])
            if len(ratio) > 1:
                closest = min(closest, float(np.sort(ratio)[1]))
            X.append(Y[i])
            reserved.append(extra[2:])
        data = np.array(X)
        assert np.diff(data[:, :, 0], axis=1).min() > 2 * e[0]
        # The last two channels play no role in selection.
        tests = np.sort(data @ M[10:].T, axis=1).transpose(0, 2, 1)
        residual = abs(tests - np.array(reserved))
        allow = tol + abs(M[10:]) @ e
        if not (residual <= allow[:, None]).all():
            raise ValueError("Reserved channels fail")
        output[name] = {
            "events": data.tolist(),
            "error": e.tolist(),
            "space_radius": rad,
            "preliminary": {
                str(x): sum(w for (_, j), w in summary.items() if x == j)
                for x in sorted({i for _, i in summary})
            },
            "closest_alternative": closest,
            "max_reserved": float(residual.max()),
            "reserved_allowance": allow.tolist(),
        }
    return output


def match(outputs, reference):
    # Only the uncertainty of a trigger display enters the match.
    # No site table, trajectory flags or times of individual visits.
    P = outputs["P"]
    Q = outputs["Q"]
    width = {}
    for h, b in outputs.items():
        trigger = max((hi - lo) / 2 for lo, hi in reference["panels"][h]["times"][:4])
        b["time_radius"] = b["error"][0] + trigger
        width[h] = b["time_radius"]
    xp, xq = np.array(P["events"]), np.array(Q["events"])
    diff = xp[:, None] - xq[None, :]
    gap = np.linalg.norm(diff[:, :, :, 1:], axis=-1).max(axis=-1)
    time = abs(diff[:, :, :, 0]).max(axis=-1)
    ok = (gap < P["space_radius"] + Q["space_radius"]) & (time < sum(width.values()))
    if not ((ok.sum(axis=0) == 1).all() and (ok.sum(axis=1) == 1).all()):
        raise ValueError("No unique set of matches")
    return {
        "Q_from_P": np.argmax(ok, axis=1).tolist(),
        "min_other": float(gap[~ok].min()),
        "largest_position_difference": float(gap[ok].max()),
        "largest_time_difference": float(time[ok].max()),
    }


def velocities(events, radius, time):
    ts = [[e[0] - time, e[0] + time] for e in events]
    return [
        secant(a[1:], b[1:], t, u, radius)
        for a, b, t, u in zip(events[:-1], events[1:], ts[:-1], ts[1:], strict=True)
    ]


def check(sets, link, clock, a):
    # Unseal location, trigger and bearing checks only after matching by cuts.
    tags = read("rail_tags")
    survey = read("rail_motion")
    assert survey["inputs"]["rail_tags.json"] == digest(HERE / "rail_tags.json")
    assert (
        tags["signals_sha256"]
        == a["signals_sha256"]
        == clock["inputs"]["rail_signals.json"]
    )
    obs = next(
        row
        for row in tags["trials"]
        if row["tag"] == "1" and row["marked"] and row["launch"] == tags["guide"][0]
    )
    from .rail_motion import lookup

    trials = {}
    for _, homes, binP, binQ, n, m in obs["rows"]:
        left = lookup(survey["panels"]["P"], binP)
        assert lookup(survey["panels"]["Q"], binQ) == left
        key = "G" + "".join(SITES[tags["guide"].index(v)] for v in homes) + SITES[left]
        assert key not in trials
        trials[key] = n + m
    assert sum(trials.values()) == tags["shots"]
    X = np.array(survey["survey"]["canonical"])
    # Rotation to the second surface test of rail_volume.
    u, v = X[1, :2]
    Y = X @ np.array([[1, 0, 0], [0, v, u], [0, u, -v]])
    audit = {}
    for h, b in sets.items():
        E = np.array(b["events"])
        compare = np.linalg.norm(E[:, :, None, 1:] - Y, axis=-1)
        assert np.all((compare <= b["space_radius"]).sum(axis=-1) == 1)
        labels = ["".join(SITES[i] for i in row) for row in np.argmin(compare, axis=2)]
        assert sorted(labels) == sorted(trials)
        dates = np.array(clock["panels"][h]["times"][:4]).mean(axis=1)
        assert abs(E[:, :, 0] - dates).max() <= b["error"][0]
        b["max_site_error"] = float(compare.min(axis=-1).max())
        b["max_display_error"] = float(abs(E[:, :, 0] - dates).max())
        b["route_check"] = labels
        audit[h] = [
            velocities(z, b["space_radius"], b["time_radius"]) for z in b["events"]
        ]
    b = sets["P"]
    measures = []
    for i, j in enumerate(link["Q_from_P"]):
        assert b["route_check"][i] == sets["Q"]["route_check"][j]
        for first, second in zip(audit["P"][i], audit["Q"][j], strict=True):
            for field in ("duration", "velocity", "speed"):
                P, Q = np.array(first[field]), np.array(second[field])
                assert np.all(
                    np.maximum(P[..., 0], Q[..., 0]) <= np.minimum(P[..., 1], Q[..., 1])
                )
            measures.append(first["speed"][0] > 0 and second["speed"][0] > 0)
    i = b["route_check"].index("GBAJ")
    j = link["Q_from_P"][i]
    return {
        "counts": trials,
        "nonzero_steps": int(sum(measures)),
        "steps": len(measures),
        "GBAJ": {"P": audit["P"][i], "Q": audit["Q"][j]},
    }


def make():
    a = read("rail_screen")
    tol, c = inverse(a)
    data = resolve(a, c, tol)
    clock = read("rail_clock")
    assert a["reference_sha256"] == digest(HERE / "rail_clock.json")
    link = match(data, clock)
    audit = check(data, link, clock, a)
    return {
        "source": {k: a[k] for k in ("release", "run", "manifest_sha256", "seed")},
        "inputs": {
            f: digest(HERE / f)
            for f in (
                "rail_screen.json",
                "rail_clock.json",
                "rail_tags.json",
                "rail_motion.json",
            )
        },
        "scope": "2a and 2b. Anonymous packets on a marked release. Triplet reference and calibrated G triggers. Display speed supplied.",
        "projection_error": tol,
        "sign_failure_upper": RISK,
        "panels": data,
        "matching": link,
        "audit": audit,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
