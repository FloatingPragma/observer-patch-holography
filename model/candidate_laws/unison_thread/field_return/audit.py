"""Control checks and four-way classification, following the two planned tests."""

import json
from itertools import combinations
import numpy as np
from scipy.special import ndtr
from ...unison_shuttle import records, response
from ...unison_shuttle.relay import prepare
from . import packet, read, run, wait

PATHS = ((281, 283, 280, 128), (281, 130, 131, 128))
WAVE = (222, 224, 358)
CODES = ((222, 0), (224, 0), (222, 1), (224, 1))


def compare_pilot():
    archive = prepare.HERE / "sample"
    if run.digest(archive / "manifest.json") != run.PILOT:
        raise ValueError("pilot changed")
    records_data = json.loads((archive / "manifest.json").read_bytes())["cases"]
    name = "shuttle/L2-117093/a"
    info, tape, _, _ = records.receive(archive, name, records_data[name])
    _, end, _, _ = response.observed(info, tape)
    y = end[13].copy()
    if y[134] != 2 or y[53] != 1:
        raise ValueError("different pilot")
    y[134], y[53] = 1, 2
    np.testing.assert_array_equal(y, run.target())


def forced_motion(pair, higher, occupied, exit_edge, release):
    """Per contact, prove the only possible motion in each of two phases.

    While the double is displaced, every other pair must be stationary.
    Once back, every pair must be stationary on that same sign vector.
    The test never uses order or the realized gains.
    """
    home = run.target()
    a, b = pair.T
    for index, winners in enumerate(higher[14:78], start=14):
        for before in (False, True):
            if (index < release and not before) or (index > release and before):
                continue
            y = occupied if before else home
            total = y[a] + y[b]
            change = total // 2 + (total & winners) - y[a]
            expected = np.zeros_like(change)
            if before and index == release:
                expected[exit_edge] = 1
            np.testing.assert_array_equal(change, expected)


def validate(key, info, tape, hands):
    start, end, gain, mesh = response.observed(info, tape)
    higher = tape["higher"] if "higher" in tape else tape["lo"] > tape["hi"]
    np.testing.assert_array_equal(start[1, list(packet.RING)], [0, 1, 1, 2, 1, 1])
    np.testing.assert_array_equal(end[1, list(packet.RING)], np.ones(6))
    for initial, path in zip(("A", "B"), PATHS, strict=True):
        for i, j in zip(path, path[1:]):
            (e,) = np.flatnonzero((mesh.pair == sorted((i, j))).all(axis=1))
            if gain[1, e] != (1 if i > j else -1) * int(key.startswith(initial)):
                raise ValueError("different first cancellation")
    close = tape["close"]
    guide = close if close.ndim == 1 else close[12, list(WAVE)]
    codes = response.sphere._codes(info).reshape(320, -1, 3).transpose(1, 0, 2)
    np.testing.assert_array_equal(hands != 0, run.law.trigger(codes))
    np.testing.assert_array_equal(start[13, [53, 55, 134, 61]], [2, 1, 1, 1])
    np.testing.assert_array_equal(
        mesh.pair[list(WAVE)], [[53, 134], [53, 61], [53, 55]]
    )
    np.testing.assert_array_equal(
        tape["lab"][13, 53], np.array([134, 61, 55])[np.argsort(-guide)]
    )
    expected = np.array([55, 134, 61] if key.startswith("A") else [55, 61, 134])
    np.testing.assert_array_equal(tape["lab"][13, 53], expected)
    np.testing.assert_array_equal(higher[13, list(WAVE)], ["X" in key, False, True])
    # Test the isolation of the moving double in both visits, through the
    # first and last slot, even if another home changes later in that write.
    incoming = codes[13, 53] // 9 % 3
    np.testing.assert_array_equal(incoming, np.ones(3))
    expected_edge = 222 if key.startswith("A") and "X" not in key else 224
    fork = np.isin(mesh.pair, [53, 61, 134]).any(axis=1)
    outgoing = np.zeros(480)
    outgoing[expected_edge] = -1
    np.testing.assert_array_equal(gain[13, fork], outgoing[fork])
    release = 14 + int("W" in key)
    rest = np.zeros_like(gain[14:78])
    rest[release - 14] = -outgoing
    np.testing.assert_array_equal(gain[14:78], rest)
    np.testing.assert_array_equal(
        end[release:78], np.broadcast_to(run.target(), (78 - release, 320))
    )
    target = run.target()
    outlet = mesh.pair[expected_edge, 1]
    target[53], target[outlet] = 1, 2
    np.testing.assert_array_equal(
        end[13:release], np.broadcast_to(target, (release - 13, 320))
    )
    forced_motion(mesh.pair, higher, target, expected_edge, release)
    return gain[:78], guide


def front(info, left, right, mask, home, write):
    # Target families of loop corners, and both ends of each targeted seam.
    mesh = read.reader.layout(info)
    origins = set()
    for a, b in mesh.pair[np.flatnonzero(mask)]:
        origins.update(set(info["faces"][a]) & set(info["faces"][b]))
    targets, edges = packet.aperture(info, home)
    seen = origins
    d = 0
    while seen.isdisjoint(targets):
        more = seen | {
            v for face in info["faces"] if not seen.isdisjoint(face) for v in face
        }
        if seen == more:
            raise ValueError("disconnected")
        seen = more
        d += 1
    by_write = abs(left["close"][:, edges] - right["close"][:, edges]).max(axis=1)
    earliest = write + d + 1
    actual = int(np.flatnonzero(by_write > 1e-12)[0] + 1)
    if actual != earliest:
        raise ValueError("front not attained")
    return dict(
        write=write, distance=d, first=actual, maximum=float(by_write[actual - 1])
    )


def joint(chart, prefix, survey):
    # No true disposition or later input is passed to this comparison.
    a, b, c = prefix
    if a != chart:
        raise ValueError("chart")
    means = [wait.at_origin(a, read.predict(a, b, c, e, wait=w))[14:] for e, w in CODES]
    observation = survey[14:]
    stats = [float(np.sum((observation - m) ** 2)) for m in means]
    winner = int(np.argmin(stats))
    scores = [
        read.statistic(observation, means[winner], m)
        for i, m in enumerate(means)
        if i != winner
    ]
    margin = min(
        read.dimension(means[i] - means[j]) / 2 for i, j in combinations(range(4), 2)
    )
    return dict(
        prediction=list(CODES[winner]),
        scores=scores,
        half_gap=margin,
        conditional_union=float(3 * ndtr(-margin)),
    )


def report():
    compare_pilot()
    packet_data = {k: packet.receive(k) for k in run.KEYS + run.FRESH}
    values = {k: validate(k, *d) for k, d in packet_data.items()}
    a, ta, _ = packet_data["A"]
    tb, tx = packet_data["B"][1], packet_data["AX"][1]
    ga, gb, gx = [values[k][0] for k in ("A", "B", "AX")]
    layout = read.reader.layout(a)
    diff = np.zeros(480, int)
    for sign, path in zip((1, -1), PATHS, strict=True):
        for x, y in zip(path, path[1:]):
            (edge,) = np.flatnonzero(
                (layout.pair == [min(x, y), max(x, y)]).all(axis=1)
            )
            diff[edge] += sign * (1 if x > y else -1)
    np.testing.assert_array_equal(ga[1] - gb[1], diff)
    baseline = ta["lo"] > ta["hi"]
    for key, (gain, guide) in values.items():
        tape = packet_data[key][1]
        higher = tape["higher"] if "higher" in tape else tape["lo"] > tape["hi"]
        changed = np.zeros_like(baseline)
        if key.startswith("B"):
            changed[1, [52, 211, 398, 402]] = True
        if "X" in key:
            changed[13, 222] = True
        if "W" in key:
            changed[14, [222, 224]] = True
            changed[15, [225, 226, 359, 431]] = True
        np.testing.assert_array_equal(higher[:78] ^ baseline, changed)
        if key.startswith("B"):
            np.testing.assert_array_equal(gain, gb)
        reference = ga if key.startswith("A") else gb
        np.testing.assert_array_equal(gain[:13], reference[:13])
        np.testing.assert_array_equal(
            gain[13, np.delete(np.arange(480), [222, 224])],
            ga[13, np.delete(np.arange(480), [222, 224])],
        )
        np.testing.assert_array_equal(guide, values[key[0]][1])
    np.testing.assert_array_equal(ga[2:13], gb[2:13])
    np.testing.assert_array_equal(ga[0], gb[0])
    np.testing.assert_array_equal(ta["close"][:13], tx["close"][:13])
    np.testing.assert_array_equal(tb["close"], packet_data["BX"][1]["close"])
    results = {}
    for key in ("A2", "AX2", "AW2", "AXW2"):
        info, tape, _ = packet_data[key]
        prefix = read.source(info, tape)
        results[key] = joint(prefix[0], prefix, wait.observed(tape))
    return dict(
        guide={k: values[k][1].tolist() for k in ("A", "B")},
        outgoing=front(a, ta, tb, diff, [53], 2),
        ring=front(a, ta, tx, ga[13] - gx[13], packet.RING, 14),
        sender=front(a, ta, tx, ga[13] - gx[13], [281], 14),
        four_way=results,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
