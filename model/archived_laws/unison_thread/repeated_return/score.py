"""Conditional scores and best distinguishability before the crossing link."""

from collections import defaultdict
import json
import numpy as np

from ...chime import ports
from ...unison_loom import reader
from ..ranging import duration, contrast, packet
from . import read, extract

DATA = read.HERE / "delivered.json"


def overlaps(turns, pulses):
    if not 3 * (turns - 1) < len(pulses) <= 3 * turns:
        raise ValueError("missing turn")
    states = []
    for rate in (1.0, 0.8):
        v = reader.RESET
        for k, (p, x) in enumerate(pulses):
            if k % 3 == 0:
                v = duration.step(rate, False) @ v
            v = ports.pulse(p, x) @ v
        np.testing.assert_allclose(
            [np.linalg.norm(v[:3]), np.linalg.norm(v[3:])],
            np.ones(2) / np.sqrt(2),
            rtol=0,
            atol=1e-11,
        )
        states.append(v)
    a, b = states
    u = np.vdot(a[:3], b[:3])
    w = np.vdot(a[3:], b[3:])
    return np.array([abs(u + w) ** 2, (abs(u) + abs(w)) ** 2])


def bound(overlap):
    d = np.sqrt(np.maximum(0, 1 - np.prod(overlap, axis=0)))
    return dict(tv_ceiling=d.tolist(), minimum_error_floor=((1 - d) / 2).tolist())


def check(key, view):
    previous = json.loads((duration.HERE / "duration.json").read_bytes())["starts"][
        key
    ]["rows"]
    reference = {(r["stations"][2], r["answer"]): r for r in previous}
    selected, matched, _ = extract.selected(key)
    if view["receipts"] != packet.archive.cases()[key]["seals"]:
        raise ValueError("changed receivers")
    early = defaultdict(list)
    known = defaultdict(int)
    controls = defaultdict(list)
    all_answers = set()
    visits = defaultdict(list)
    errors = []
    for (tag, opportunities), record in zip(selected, view["rows"], strict=True):
        if tuple(record["tag"]) != tag or tuple(record["delays"]) != opportunities:
            raise ValueError("unaligned path")
        a, m, b, q, d, r, s, u = tag
        for role in ("A", "M"):
            info = record[role]
            (_, h, j), t0, t1 = extract.timing(tag, role)
            begin, sign = info["signs"]
            if abs(sign) != 1 or abs(begin) != 1 or (j, t1) in all_answers:
                raise ValueError("invalid answer")
            all_answers.add((j, t1))
            prior = reference.get((j, t1))
            if role == "M" and t1 <= read.EARLY and prior is None:
                raise ValueError("missing earlier sign")
            if prior is not None:
                if (
                    prior["sign"] != sign
                    or prior["reset"] != t0
                    or prior["stations"][1] != h
                ):
                    raise ValueError("changed earlier sign")
            if u <= read.EARLY:
                known[role] += int(prior is not None)
                if prior:
                    np.testing.assert_array_equal(prior["nominal"][:3], info["nominal"])
                if info["uniform"] > duration.PAD:
                    raise ValueError("late link")
                errors.append(info["uniform"])
                early[role].append(dict(**info, sign=sign))
                if prior is None:
                    controls[role].append(early[role][-1])
            if tag in matched:
                ov = overlaps(t1 - t0, info["pulses"])
                visits[tag[:3]].append((tag, role, ov, [begin, sign]))
    late = []
    for route, group in visits.items():
        trips = {}
        for tag, role, ov, pair in group:
            trips.setdefault(tag, dict(tag=tag))[role] = dict(signs=pair, **bound([ov]))
        late.append(
            dict(
                route=route,
                trips=list(trips.values()),
                bounds={
                    role: bound(
                        [ov for _, r, ov, _ in group if role == "both" or role == r]
                    )
                    for role in ("A", "M", "both")
                },
            )
        )
    return dict(
        distinct_answers=len(all_answers),
        matched=late,
        max_uniform=max(errors),
        already_reported=known,
        through_75={role: contrast.score(rows) for role, rows in early.items()},
        without_previous={
            role: contrast.score(rows) for role, rows in controls.items()
        },
    )


def timing_counterexamples(summary):
    same_wait, controlled, missing, reverse, first = [], [], [], [], []
    for route, x, y in summary["matched"]:
        q, d, r, s, u, e, inward = x
        Q, D, R, S, U, E, L = y
        if q != Q:
            continue
        case = (route, x, y)
        if s - r == S - R and u - d != U - D:
            same_wait.append(case)
            if (e, inward) == (E, L):
                controlled.append(case)
        if s - r != S - R and u - d == U - D:
            missing.append(case)
        if ((s - r) - (S - R)) * ((u - d) - (U - D)) < 0:
            reverse.append(case)
        if s - r != S - R and (r - d, u - s) == (R - D, U - S) == (e, inward) == (E, L):
            first.append(case)
    return dict(
        equal_wait_unequal_round=len(same_wait),
        even_with_both_opportunities=len(controlled),
        first_example=controlled[:1],
        unequal_wait_equal_round=len(missing),
        opposite_order=len(reverse),
        matched_first_slots_unequal_wait=len(first),
    )


def report():
    meta = json.loads(DATA.read_bytes())
    if meta["manifest"] != packet.pins()["manifest"] or meta[
        "census"
    ] != extract.digest(extract.CASES):
        raise ValueError("different extraction")
    summaries = json.loads(extract.CASES.read_bytes())["starts"]
    out = {}
    for key in packet.keys():
        out[key] = check(key, meta["starts"][key]) | dict(
            timing=timing_counterexamples(summaries[key])
        )
    return dict(source=extract.digest(DATA), starts=out)


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
