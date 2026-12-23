"""Two disjoint projections of incoming triplets. Reveal the preparation at scoring."""

from random import Random
import json
import numpy as np
from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_corners.kernel import prepared
from .kernel import release
from .late_trial import obscure
from . import byte_reader, turn_reader, surface_fit, turn_frames


def read(book, seed):
    n = book.shape[1]
    lanes, offsets = obscure(n, seed)
    names = lanes[:, 0] // 3
    rng = Random(seed + 3000)
    slots = np.array([rng.sample(range(3), 3) for _ in names])
    raw = book[:, names[:, None, None], slots[:, :, None], (lanes % 3)[:, None, :]]

    def project(p, shift, w):
        r = Random(seed + shift)
        scales = np.array([r.randrange(1, p) for _ in names])
        z = (raw % p).astype(np.int64)
        reports = (
            (z.transpose(0, 1, 3, 2) @ w) * scales[None, :, None, None] % p
        ).astype(np.uint8)
        x = np.stack(
            [
                reports[8 + o : 30 + o, i].transpose(1, 2, 0)
                for i, o in enumerate(offsets)
            ]
        )
        y = reports[30 + max(offsets) : 38 + max(offsets)].reshape(8, -1, len(w[0]))
        return x, y, scales

    sums = project(byte_reader.P, 2000, [[1], [1], [1]])
    w = turn_reader.W
    contrasts = project(turn_reader.P, 4000, [[1, 1], [w, w * w], [w * w, w]])
    return sums, contrasts, lanes, offsets, slots


def calibrate(data):
    rule = byte_reader.recover(data)
    initial = np.concatenate(
        [v[:, 19 - o : 22 - o] for v, o in zip(data, rule.starts, strict=True)]
    ).T.astype(np.int64)
    return rule, rule.extend(initial, 0, 11 + int(max(rule.starts)))[-8:]


def loops(connection):
    slots = connection.slots()
    faces = surface_fit.surface(connection.mate)
    pinned = 0
    for ring in faces:
        transport = np.arange(3)
        for d in ring:
            transport = slots[d, transport]
        fixed = np.flatnonzero(transport == np.arange(3))
        if len(fixed) != (1 if len(ring) == 5 else 3):
            raise ValueError("Wrong number of fixed slots")
        if len(fixed) == 1:
            pinned += 1
    return pinned


def run(level, root, seed, control=False):
    screen = Screen(level)
    opening = law.opening(screen, seed)
    rank = np.arange(screen.n_corners)[::-1] if level % 2 else None
    if control:
        _, book, digest = prepared(screen, opening, 40, root, rank)
    else:
        book, digest = release(screen, opening, 40, root, rank)
    sums, contrast, lanes, offsets, slots = read(book, seed)
    total, sforecast = calibrate(sums[0][:, :, 0])
    connection = turn_reader.recover(contrast[0])
    forecast = connection.forecast(contrast[0])
    no_turn = connection.forecast(contrast[0], omit=True)
    no_map = connection.forecast(contrast[0], straight=True)
    pinned = loops(connection)
    rings, choices = turn_frames.register(connection)
    if len(choices) != 1:
        raise ValueError(f"Found {len(choices)} registrations")
    if not np.array_equal(total.mate, connection.mate) or not np.array_equal(
        total.starts, connection.starts
    ):
        raise ValueError("The two readings disagree")
    # Only the trial controller may use these labels.
    actual = (3 * screen.across + screen.back).ravel()
    ids = lanes.ravel()
    mate = connection.mate
    if not np.array_equal(ids[mate], actual[ids]) or not np.array_equal(
        offsets, connection.starts
    ):
        raise ValueError("Wrong matching")
    labelled = slots.repeat(3, axis=0)
    expected = (ids[:, None] % 3 + ids[mate, None] % 3 + 1 - labelled) % 3
    measured = np.take_along_axis(labelled[mate], connection.slots(), axis=1)
    if not np.array_equal(expected, measured):
        raise ValueError("Wrong corner correspondence")
    turn_frames.check_labels(screen, lanes, slots, rings, choices[0])
    p = turn_reader.P
    if np.any((connection.turn[mate] + connection.eta * connection.turn) % p):
        raise ValueError("Incompatible orientations")
    parity = np.where((slots[:, 1] - slots[:, 0]) % 3 == 1, 1, -1)
    gain = 5 if control else 315
    if np.any((connection.turn - gain * parity.repeat(3)) % p):
        raise ValueError("Wrong local circulation")
    first = book[0].sum(axis=1).ravel()
    d = 5 if control else (abs(first[actual[ids]]) // gain - 1).astype(np.int64)
    if np.any((connection.h * d) % p != 1) or np.any(
        (total.h * d) % byte_reader.P != 1
    ):
        raise ValueError("Wrong rate")
    if not np.array_equal(sforecast, sums[1][:, :, 0]) or not np.array_equal(
        forecast, contrast[1]
    ):
        raise ValueError("Wrong held reports")
    return dict(
        level=level,
        root=root,
        reverse=bool(level % 2),
        seed=seed,
        control=control,
        sha256=digest,
        lanes=len(ids),
        trials=2 * len(ids) * (len(ids) - 3) * len(turn_reader.LAGS),
        pinned=pinned,
        registered=int(choices[0].size),
        sum_held=sforecast.size,
        contrast_held=forecast.size,
        no_turn_misses=int(np.count_nonzero(no_turn != contrast[1])),
        straight_misses=int(np.count_nonzero(no_map != contrast[1])),
    )


def survey(control=False):
    return [run(l, r, 14130294 + l, control) for l, r in enumerate((0, 12, 7))]


def routing(level):
    seed = 14130297 + level
    s = Screen(level)
    root = (0, 12, 7)[level]
    rank = np.arange(s.n_corners)[::-1] if level % 2 else None
    opening = law.opening(s, seed)
    fits = []
    repairs = []
    for straight in (False, True):
        _, b, sha = prepared(s, opening, 40, root, rank, straight=straight)
        sums, c, lanes, offsets, slots = read(b, seed)
        total, sforecast = calibrate(sums[0][:, :, 0])
        route = turn_reader.recover(c[0], repairs if straight else None)
        forecast = route.forecast(c[0])
        if not np.array_equal(total.starts, route.starts) or not np.array_equal(
            total.mate, route.mate
        ):
            raise ValueError("Independent network mismatch")
        if not np.array_equal(forecast, c[1]) or not np.array_equal(
            sforecast, sums[1][:, :, 0]
        ):
            raise ValueError("Control missed")
        rings, choices = turn_frames.register(route)
        if straight:
            if choices:
                raise ValueError("Equal slots fit the same registration")
        else:
            if len(choices) != 1:
                raise ValueError("Expected unique registration")
            turn_frames.check_labels(s, lanes, slots, rings, choices[0])
        fits.append((b.sum(axis=2), route, sha, c))
    (base, match, d1, c1), (other, straight, d2, c2) = fits
    if not np.array_equal(base, other) or any(
        not np.array_equal(getattr(match, k), getattr(straight, k))
        for k in ("mate", "starts", "h", "a", "turn")
    ):
        raise ValueError("Additional change beyond the slot maps")

    def misses(rule, target):
        return int(np.count_nonzero(rule.forecast(target[0]) != target[1]))

    return dict(
        level=level,
        root=root,
        reverse=bool(level % 2),
        seed=seed,
        sha256=[d1, d2],
        joint=[list(q) for q in repairs],
        directed=len(match.mate),
        equal_sums=base.size,
        held_each=c1[1].size,
        matched_on_straight=misses(match, c2),
        straight_on_matched=misses(straight, c1),
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--control", action="store_true")
    mode.add_argument("--routing", action="store_true")
    args = parser.parse_args()
    print(
        json.dumps(
            [routing(i) for i in (0, 1, 2)] if args.routing else survey(args.control),
            indent=2,
        )
    )
