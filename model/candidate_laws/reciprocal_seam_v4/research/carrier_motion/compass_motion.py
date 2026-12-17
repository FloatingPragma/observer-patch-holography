"""Compare the separate colour measurement and the monitored transfer records."""

import json
from math import exp

import numpy as np

from . import compass_map as c
from .registration import HERE, digest

M = c.M
SIGNS = HERE / "compass_ranges.json"
MOVES = HERE / "compass_motion.json"
SIGN_ERROR = 3e-6
DS = 54 * SIGN_ERROR
RULES = ("P_side", "T_side")


def square(counts):
    assert len(counts) == 12
    angle = np.pi * np.arange(12) / 6
    w = sum(2 * a * a * np.cos(a * angle) for a in range(1, 6)) + 36 * np.cos(6 * angle)
    w /= 8
    assert abs(abs(w).sum() - 54) < 1e-12
    return float(w @ (np.array(counts) / 2**43 - 1))


def checks(rows, fore):
    d = np.zeros((9, 9))
    failures = {}
    turns = {}
    err = 0
    for path, readings in rows.items():
        i, j = M.index(path[0]), M.index(path[-1])
        z = square(readings["outgoing"])
        targets = [(f["squares"][i][j], f["bounds"][i][j]) for f in fore.values()]
        for rule in RULES:
            value = square(readings[rule])
            if rule == "P_side" and i != j:
                d[i, j] = d[j, i] = value
            for a, b in targets:
                assert abs(value - a) < b + DS
                err = max(err, abs(value - a))
        if abs(z - targets[0][0]) > 0.01:
            failures[path] = z - targets[0][0]
        if "switch_PW" in readings:
            turns[path] = square(readings["switch_PW"]) - targets[0][0]
            assert abs(turns[path]) > 1.1
        if path[0] + path[-1] == "PT":
            pilot = {rule: readings[rule][3] / 2**43 - 1 for rule in RULES}
    assert np.count_nonzero(d) == 72
    # Locate the other five stations using the six base squares and three
    # scalar products per point, then check the unused distances.
    G = (d[0, :, None] + d[0, None, :] - d) / 2
    basis = G[1:4, 1:4]
    assert np.linalg.eigvalsh(basis)[0] > 0.104
    coeff = np.linalg.solve(basis, G[1:4]).T
    predicted = coeff @ basis @ coeff.T
    x = np.array(fore["P"]["words"])
    perms = np.linalg.solve(x[1:4].T, x.T).T
    assert np.linalg.norm(coeff - perms, axis=1).max() < 0.015
    check = np.diag(predicted)[:, None] + np.diag(predicted)[None, :] - 2 * predicted
    return {
        "maximum_discrepancy": err,
        "outgoing_errors": failures,
        "quarter_at_T": pilot,
        "switch_errors": turns,
        "inferred_words": coeff.tolist(),
        "largest_word_error": np.linalg.norm(coeff - perms, axis=1).max(),
        "distance_residual": abs(check - d).max(),
        "squares": d.tolist(),
    }


def home_route(groups, home):
    path = "P"
    for k, bit in enumerate(home):
        assert bit in "01"
        site = path[-1]
        touched = [e for e in groups[k % len(groups)] if site in e]
        if bit == "0":
            (edge,) = touched
            site = edge.replace(site, "")
        path += site
    return path


def field_route(word):
    path = "P"
    for i in range(0, len(word), 2):
        a, b = word[i : i + 2]
        if a == ".":
            assert b == "."
            path += path[-1]
        else:
            assert a == path[-1] and b in M
            path += b
    return path


def trajectory(survey, path, groups):
    x = np.array(survey["positions"])[[M.index(l) for l in path]]
    intervals = []
    active = []
    v = []
    for k, a in enumerate(path[:-1]):
        use = [e for e in groups[k % len(groups)] if a in e]
        if use:
            (edge,) = use
            assert path[k + 1] in edge
            t = survey["clock"][edge]["interval"]
            active.append(k)
            intervals.append(t)
            v.append((x[k + 1] - x[k]) / t)
        else:
            assert a == path[k + 1]
    return x, np.array(v), active, intervals


def compare(bank, plan):
    A, B = plan["surveys"].values()
    transform = plan["T_to_P"]
    rot = np.array(transform["matrix"])
    add = np.array(transform["translation"])
    cnt = np.zeros((7, 9), dtype=np.int64)
    groups = bank["matches"]
    positional = velocity = 0
    example = []
    for home, field, n in bank["paired"]:
        assert n > 0 and len(home) == 6 and len(field) == 12
        a, b = home_route(groups, home), field_route(field)
        assert a == b
        for i, l in enumerate(a):
            cnt[i, M.index(l)] += n
        x, v, active, ints = trajectory(A, a, groups)
        y, w, seen, other = trajectory(B, b, groups)
        assert active == seen
        positional = max(positional, np.linalg.norm(y @ rot + add - x, axis=1).max())
        velocity = max(velocity, np.linalg.norm(w @ rot - v, axis=1).max())
        if "T" in a:
            end = a.index("T")
            assert active[:end] == list(range(end))
            changes = np.diff(x[: end + 1], axis=0)
            steps = changes[np.linalg.norm(changes, axis=1) > 0.1]
            least = np.linalg.svd(steps, compute_uv=False)[-1]
            assert len(steps) == 3 and least > 0.324
            example.append(
                {
                    "record": a,
                    "home": home,
                    "electric": field,
                    "count": n,
                    "least_singular": least,
                    "intervals_home": ints[:end],
                    "intervals_remote": other[:end],
                    "positions_home": x[: end + 1].tolist(),
                    "positions_remote": y[: end + 1].tolist(),
                    "velocities_home": v[:end].tolist(),
                    "velocities_remote": w[:end].tolist(),
                }
            )
    assert (cnt.sum(axis=1) == 2**34).all() and len(example) == 1
    watched = cnt / 2**34
    unseen = np.array(bank["unmonitored"]) / 2**34
    assert abs(watched[:6] - unseen[:6]).max() < 1e-4
    assert watched[6, 0] - unseen[6, 0] > 0.01
    return {
        "paths": len(bank["paired"]),
        "maximum_position_difference": positional,
        "maximum_velocity_difference": velocity,
        "arrival": example[0],
        "home_at_six": [watched[6, 0], unseen[6, 0]],
        "maximum_before_six": abs(watched[:6] - unseen[:6]).max(),
    }


def make():
    signs = json.loads(SIGNS.read_bytes())
    plan = json.loads(c.PLAN.read_bytes())
    motion = json.loads(MOVES.read_bytes())
    assert plan["signals_sha256"] == digest(c.RAW)
    for data in (signs, motion):
        assert (
            data["forecast_sha256"] == digest(c.PLAN)
            and data["manifest_sha256"] == plan["manifest_sha256"]
        )
    assert (
        signs["attempts"] == 2**44
        and motion["trials"] == 2**34
        and motion["order"] == M
    )
    ranges = {
        via: checks(rows, plan["surveys"]) for via, rows in signs["routes"].items()
    }
    travels = {via: compare(rows, plan) for via, rows in motion["releases"].items()}
    num = sum(
        len(row) * 12 for rows in signs["routes"].values() for row in rows.values()
    )
    return {
        "manifest_sha256": plan["manifest_sha256"],
        "forecast_sha256": digest(c.PLAN),
        "ranges_sha256": digest(SIGNS),
        "motion_sha256": digest(MOVES),
        "transfer": travels,
        "colour": ranges,
        "sign_means": num,
        "sign_bound": 2 * num * exp(-(2**43) * (SIGN_ERROR - 1e-10) ** 2),
        "motion_bound": 2
        * (2 * 7 * 9 * 2 + 22)
        * exp(-2 * 2**34 * (5e-5 - 1e-10) ** 2),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
