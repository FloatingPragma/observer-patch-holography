"""First active read of the hand held at 14. Erase only its held pulse order."""

import json
from math import log, sqrt

import numpy as np

from ...chime import ports
from ...unison_loom import reader
from ...unison_reply import front, packet
from .. import trace
from . import remote, remote_score as detector

SITE, WAIT = 14, remote.WAIT


def orders(tape, shift, q, s):
    """Retain the opening appointment, then rank using previous outward closes."""
    actual = tape["lab"][:WAIT, SITE]
    outward = tape["close"][: WAIT - 1, detector.EDGES] * detector.OUT
    peers = np.asarray(detector.PEERS)

    def rank(y):
        score = q * y
        if np.min(np.diff(np.sort(score, axis=1), axis=1)) < 1e-10:
            raise ValueError("unresolved tie")
        return np.vstack((actual[0], peers[np.argsort(score, axis=1)]))

    np.testing.assert_array_equal(rank(outward), actual)
    return actual, rank(outward - s * shift)


def predict(info, tape, shift):
    """Return first detector coordinates and plus probabilities, without signs."""
    mesh = reader.layout(info)
    words, lab = front._words(info), tape["lab"]
    gain = front._gains(mesh, words, lab)
    after = words // 3 % 3
    ask = (after != words // 27).any(2) & (after[:, :, -1] == 1)
    q, s = 1 - info["initial_loads"][SITE], int(gain[0, 0])
    expected = np.zeros_like(gain[:WAIT])
    expected[0, 0] = s
    np.testing.assert_array_equal(gain[:WAIT], expected)
    if abs(q) != 1 or ask[:WAIT, [SITE, *detector.PEERS]].any():
        raise ValueError("changed held exposure")
    actual, erased = orders(tape, shift, q, s)
    changes = int(np.any(actual != erased, axis=1).sum())
    edges = {tuple(pair): e for e, pair in enumerate(mesh.pair)}
    step = trace._clock()
    angles = (tape["lo"] - tape["hi"]) / sqrt(12)
    rays = np.tile(reader.RESET, (2, 1))
    home, path = SITE, []
    result = dict(
        q=q, source=s, changed=changes, write=None, site=None, draw=None, plus=None
    )
    for k, slots in enumerate(lab):
        turns = reader.pulses(ports.H[mesh.port], angles[k])
        if k == 0:
            links = turns.copy()
            electric = np.zeros_like(links)
        rays = rays @ step.T
        if k < WAIT:
            for v, sequence in zip(rays, (actual[k], erased[k]), strict=True):
                for other in sequence:
                    e = edges[min(home, other), max(home, other)]
                    pulse = turns[e] if home < other else reader.adjoint(turns[e])
                    v[:] = pulse @ v
            if k == WAIT - 1:
                held = rays.copy()
        else:
            # Same actual release, every later pulse, transfer and link on both.
            for a, b in front._contacts(slots):
                if home not in (a, b):
                    continue
                e = edges[a, b]
                forward = home == a
                pulse = turns[e] if forward else reader.adjoint(turns[e])
                rays = rays @ pulse.T
                if gain[k, e]:
                    link = links[e] if forward else reader.adjoint(links[e])
                    rays = rays @ link.T
                    home = a + b - home
                    path.append((k + 1, home))
            if ask[k, home]:
                a = rays[:, 0] + (-1j if home % 2 else 1) * rays[:, 3]
                p = abs(a) ** 2 / 2
                if not np.all((0 < p) & (p < 1)):
                    raise ArithmeticError("unresolved sign probability")
                result.update(
                    write=k + 1,
                    site=int(home),
                    draw=int(ask[:k].sum() + ask[k, :home].sum()),
                    plus=p.tolist(),
                )
                break
        _, gradient = reader.loops_and_gradient(mesh, links)
        electric += gain[k, :, None, None] * reader.Y - reader.H * gradient
        links = links @ reader.drift(electric)
    result["crossings"] = len(path)
    return result, path, actual, erased, held


def score(rows):
    scored = [row for row in rows if row["write"] is not None]
    p = np.array([row["plus"] for row in scored]).reshape(-1, 2)
    y = np.array([row["sign"] for row in scored])
    terms = np.log(np.where(y[:, None] > 0, p, 1 - p))
    gap = terms[:, 0] - terms[:, 1]
    return dict(
        arms=len(rows),
        read=len(scored),
        unread=len(rows) - len(scored),
        plus=int(sum(y == 1)),
        changed=sum(r["changed"] > 0 for r in rows),
        changed_writes=sum(r["changed"] for r in rows),
        differing_forecasts=int(sum(abs(p[:, 0] - p[:, 1]) > 1e-10)),
        mean_absolute_change=float(abs(p[:, 0] - p[:, 1]).sum() / len(rows)),
        sign_hits=np.sum((p > 0.5) == (y[:, None] > 0), axis=0).tolist(),
        log_scores=terms.sum(0).tolist(),
        log_ratio=float(gap.sum()),
        favors_recorded=int(sum(gap > 1e-10)),
        favors_erased=int(sum(gap < -1e-10)),
        tied=int(sum(abs(gap) <= 1e-10)),
    )


def paired(records, paths, observed):
    """Matched reversal check. Paths need not have identical pulse or link matrices."""
    left, right = records[-1], records[1]
    same_order = np.array_equal(observed[-1], observed[1])
    read = all(r["write"] is not None for r in (left, right))
    same_detector = read and (left["site"], left["write"]) == (
        right["site"],
        right["write"],
    )
    same_path = same_detector and paths[-1] == paths[1]
    same_draw = read and left["draw"] == right["draw"]
    changed = read and left["sign"] != right["sign"]
    return np.array(
        [
            read,
            not same_order,
            changed,
            same_detector,
            same_path,
            same_draw,
            same_path and same_draw,
            same_path and same_draw and changed,
            same_order and changed,
        ],
        dtype=int,
    )


def first_draw(left, right):
    """One observation per signed pair, at the first qualifying detector draw.

    If both signs use the same uniform index, intersect their threshold
    intervals. No actual uniform value or outcome at a later index is needed.
    """
    available = [r for r in (left, right) if r["draw"] is not None]
    if not available:
        return 0, np.zeros(2)
    first = min(r["draw"] for r in available)
    chosen = [r for r in available if r["draw"] == first]
    lo, hi = np.zeros(2), np.ones(2)
    for row in chosen:
        if row["sign"] > 0:
            hi = np.minimum(hi, row["plus"])
        else:
            lo = np.maximum(lo, row["plus"])
    if np.any(hi - lo <= 1e-10):
        raise ArithmeticError("unresolved joint probability")
    return len(chosen), np.log(hi - lo)


def matches(pairs):
    sizes, ll = zip(*pairs, strict=True)
    sizes, ll = np.asarray(sizes), np.asarray(ll)
    gap = ll[:, 0] - ll[:, 1]
    return dict(
        by_size=np.bincount(sizes, minlength=3).tolist(),
        log_scores=ll.sum(0).tolist(),
        log_ratio=float(gap.sum()),
        ties_log_ratio=float(gap[sizes == 2].sum()),
        earlier_log_ratio=float(gap[sizes == 1].sum()),
        smallest_leave_one_out=float(gap.sum() - gap.max()),
        max_trial=int(gap.argmax()),
    )


def report():
    selected = np.random.default_rng([remote.SEED, 2]).choice([-1, 1], remote.N)
    primary, opposite, neutral, checks = [], [], [], []
    data, pairs = {}, []
    hold_error = contrast_error = 0.0
    last = 0
    for case, delivery in zip(remote.cases(), remote.load(), strict=True):
        name, n, q, s = case
        key, (info, tape, signs) = delivery
        if key != name:
            raise ValueError("different trial")
        if s == -1:
            records, paths, observed, removed, rays, contrasts = {}, {}, {}, {}, {}, {}
        mu = detector.template(info)
        shift = np.vstack((np.zeros(3), mu[:-1, 6:9]))
        inputs = {x: tape[x] for x in ("lo", "hi", "lab", "close")}
        row, paths[s], observed[s], removed[s], rays[s] = predict(info, inputs, shift)
        if (row["q"], row["source"]) != (q, s):
            raise ValueError("wrong preparation")
        row["sign"] = None
        if row["write"] is not None:
            sign = signs[row["write"] - 1, row["site"]]
            if abs(sign) != 1:
                raise ValueError("missing sign")
            row["sign"] = int(sign)
            last += int(row["write"] == len(signs))
        contrasts[s] = (tape["lo"] - tape["hi"])[:WAIT, detector.EDGES]
        data[name] = records[s] = row
        if s == 1:
            primary.append(records[selected[n]])
            opposite.append(records[-selected[n]])
            neutral.append(records[0])
            for arm in (-1, 0, 1):
                np.testing.assert_array_equal(removed[arm], observed[0])
                hold_error = max(
                    hold_error, float(np.max(abs(rays[arm][1] - rays[0][0])))
                )
                contrast_error = max(
                    contrast_error, float(np.max(abs(contrasts[arm] - contrasts[0])))
                )
            checks.append(paired(records, paths, observed))
            pairs.append(first_draw(records[-1], records[1]))
    if max(hold_error, contrast_error) > 1e-10:
        raise ValueError("mismatched preparations")
    fields = [
        "both_read",
        "different_order",
        "different_sign",
        "same_detector",
        "same_path",
        "same_draw",
        "same_path_draw",
        "same_path_draw_changed",
        "same_order_changed",
    ]
    return dict(
        receipt=packet.digest(remote.BOOK),
        cutoff=log(100),
        triplets=len(primary),
        executions=len(data),
        first_at_consent=last,
        primary=score(primary),
        opposite=score(opposite),
        neutral=score(neutral),
        reversal=dict(zip(fields, np.sum(checks, axis=0).tolist(), strict=True)),
        paired_first_draw=matches(pairs),
        max_contrast_error=contrast_error,
        max_held_replay_error=hold_error,
        selected=selected.tolist(),
        cases=data,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
