"""Test the free signal passing the second charged contact on Level 202."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from ..direction import read as direction
from .. import read as echo

HERE = Path(__file__).resolve().parent
REL = 37


def exterior(p):
    """Predict the first two readings from a unit face mark, before the launch."""
    pairs = list(zip(p["left"], p["right"], strict=True))
    held = next(i for i, (a, b) in enumerate(pairs) if min(a, b) >= 4)
    assert (pairs[REL], pairs[held]) == ((2, 5), (4, 18))
    assert p["ids"][:4] == [77348, 77458, 77339, 77352]
    assert all(max(a, b) < 4 and min(a, b) >= 0
               for a, b in pairs if {a, b}.intersection({0, 1, 3}))
    assert all(b >= 0 for a, b in pairs if a == 2)
    # First and second exterior increments for a unit input at face 2.
    c = [F(0)]*len(p["ids"])
    for a, b in pairs:
        if a == 2 and b >= 4:
            c[b] += F(6, 9*p["corners"][b])
    second = [2*v for v in c]
    for a, b in pairs:
        delta = c[a] - (c[b] if b >= 0 else 0)
        second[a] -= F(6, 9*p["corners"][a])*delta
        if b >= 0:
            second[b] += F(6, 9*p["corners"][b])*delta
    gain = c[4]-c[18]
    next_gain = second[4]-second[18]
    excess = c[5] + next_gain/gain
    assert (c[5], gain, next_gain, excess) == (F(2, 9), -F(5, 18), -F(59, 162), F(23, 15))
    return held, gain, excess


def travel(p, initial, count):
    """Retain differences only. The reader uses the certified prefix on each tap."""
    out = [initial]
    flux = [F(0)]*len(p["ids"])
    for _ in range(count):
        e, flux = echo.step(p, out[-1], flux)
        out.append(e)
    return out


def onset(trace):
    return next(i for i, value in enumerate(trace) if value)


def prediction(near, gain, excess):
    """Read the first two nonzero-front samples at 37 and predict those at 68."""
    n = onset(near)
    return n + 1, gain*near[n], gain*(near[n+1]+excess*near[n])


def shifted(six, n):
    return -F(3, 4)*(9*six[n-1]-11*six[n]+9*six[n+1])


def replay(p, labels, held, gain, excess):
    traces, records = {}, {}
    for name, choices, count in [
        ("idle", (), 3), ("six", (6,), 4), ("seven", (7,), 3),
        ("both", (6, 7), 3), ("silent", (4, 6), 3),
    ]:
        delta = direction.launch(p, labels, choices)
        rows = travel(p, delta, count)
        near, far = ([row[i] for row in rows] for i in (REL, held))
        traces[name] = near, far
        block = dict(launches=list(choices), near=list(map(str, near)), far=list(map(str, far)))
        if name in {"idle", "silent"}:
            assert not any(near + far)
        else:
            t, first, second = prediction(near, gain, excess)
            assert (onset(far), far[t], far[t+1]) == (t, first, second)
            block.update(predicted_count=t, predicted_readings=[str(first), str(second)],
                         near_ratio=str(near[t]/near[t-1]), far_ratio=str(far[t+1]/far[t]))
        records[name] = block
    for near_or_far in range(2):
        six, seven, both = (traces[key][near_or_far] for key in ("six", "seven", "both"))
        assert all(seven[t] == shifted(six, t) == both[t]-six[t] for t in range(1, 4))
    return traces, records


def reply(p, labels, traces):
    # A sharp threshold on matched mean differences. The original launch is 6.
    launch = direction.launch(p, labels, (REL,))
    assert launch[REL] == 3
    src = traces["six"][0]
    assert src[:3] == [0, 0, F(4, 1539)]
    threshold = F(2, 1539)
    out = {}
    for key, sample, delay, enabled in [
        ("blank", traces["idle"][0], 0, True), ("blocked", src, 0, False),
        ("live", src, 0, True), ("late", src, 1, True),
        ("wrong_launch", traces["seven"][0], 0, True),
    ]:
        emit = enabled and sample[2] > threshold
        # Differences vs identical launch with no response, so no unknown exterior.
        prefix = [z[6] for z in travel(p, launch if emit else [F(0)]*len(launch), 2)]
        result = [F(0)]*(2+delay) + prefix
        assert not any(result[:-1]) and result[-1] == (-F(1, 513) if emit else 0)
        out[key] = dict(emit=emit, sender_difference=list(map(str, result)))
    # Coherent splitter on 37. The current at the second operation reports order.
    transfer = src[2]/direction.launch(p, labels, (6,))[6]
    assert transfer == prefix_unit(p)
    rotation = -2*F(1, 108)*launch[REL]*src[2]
    return dict(relay_threshold=str(threshold), free=out,
                one_way_gain=str(transfer), coherent_count=5,
                coherent_rotation=str(rotation), coherent_amplitude_per_visibility=str(-F(3, 2)*transfer))


def prefix_unit(p):
    e = [F(0)]*len(p["taps"])
    e[REL] = F(1)
    return travel(p, e, 2)[-1][6]


def finite_phases(six, seven):
    """Use two real components a + b z at z² = 2 cos(ω) z − 1."""
    rows = []
    for cosine in (F(2, 3), F(11, 18), F(1, 2)):
        def components(coeffs):
            a, b = F(0), F(0)
            for value in reversed(coeffs):
                a, b = value-b, a+2*cosine*b
            return a, b

        left = components(six[:4])
        right = components(seven[:4])
        # Add endpoints omitted when shifting the three samples of six.
        edge = components([-six[1], six[0], 0, six[4], -six[3]])
        corrected = tuple(v+F(27, 4)*w for v, w in zip(right, edge, strict=True))
        a, b = left
        assert a or b
        scale = corrected[0]/a if a else corrected[1]/b
        assert corrected == (scale*a, scale*b)
        assert scale == -F(3, 4)*(18*cosine-11)
        assert right[1]*a != right[0]*b
        rows.append(dict(cosine=str(cosine), unadjusted_collinear=False,
                         adjusted_ratio=str(scale)))
    return rows


def record(full=False):
    p, labels, internal = direction.prepare(full)
    assert len(internal) == 13
    held, gain, excess = exterior(p)
    traces, pulses = replay(p, labels, held, gain, excess)
    source = (direction.HERE / "record.json").read_bytes()
    assert json.loads(source) == direction.record()
    return dict(
        release=echo.native.stock.m.RELEASE, run=echo.native.stock.m.RUN,
        manifest_sha256=echo.native.stock.m.PIN, shot=0, direction_sha256=sha256(source).hexdigest(),
        contacts={str(i): p["taps"][i][:6] for i in [6, 7, 23, REL, held]},
        held_tap=held, first_gain=str(gain), second_ratio_excess=str(excess),
        pulses=pulses, relay=reply(p, labels, traces),
        filter_coefficients=[str(-F(3, 4)*w) for w in (9, -11, 9)],
        finite_phases={key: finite_phases(traces["six"][i], traces["seven"][i])
                       for i, key in enumerate(("near", "far"))},
        sign_change_cosine="11/18", measured_oblique_angle=False,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable the receipt checks.")
    result = record(args.full)
    if args.verify:
        assert result == json.loads((HERE / "record.json").read_bytes())
        print("Verified both forward readings, sharp reply and filter.")
    else:
        print(json.dumps(result, ensure_ascii=False, indent=2))
