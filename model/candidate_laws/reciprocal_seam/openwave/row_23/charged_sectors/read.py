"""Reconstruct rates and signed gains without using the acquisition propagator."""

from fractions import Fraction as F
import json
from math import asin, acos, sqrt
from pathlib import Path

from ..mobile_response import ramp
from ..mobile_response.circuits import digest
from ..mobile_response.read_ramps import certificate as lower
from .certificate import certify

HERE = Path(__file__).resolve().parent
OUT = HERE / "records.json"
PRIOR = HERE.parent / "mobile_response"


def clock(record, bracket):
    t = 2 * record["actions"] * asin(sqrt(record["dimer_hits"] / 10**20))
    v = record["signed_work_x1e11"]
    a, b, c, d = v
    assert abs(b - a) > 10**4 and 0 < record["accepted_x1e11"] < 10**11
    assert bracket[1] * t < 3
    co = F(c - a, 2 * (b - a)) - 1
    predicted = a + (b - a) * (1 + 2 * co) ** 2
    assert abs(predicted - d) < 200 and round(predicted) == record["held_work_x1e11"]
    rate = acos(float(co)) / t
    assert bracket[0] - 1e-7 < rate < bracket[1] + 1e-7
    assert abs(rate - record["inferred_rate"]) < 1e-7
    return round(rate, 7)


def gains(item, bounds, which):
    positions = item["position_and_odd_work_x9"]
    allowed = {
        (c, lower_pos)
        for c in range(10)
        for lower_pos in (range(10) if which == "both" else [-1])
        if lower_pos != c
    }
    for c, lower_pos, even, forward, backward in positions:
        assert (c, lower_pos) in allowed
        allowed.remove((c, lower_pos))
        assert even == c - 3 * max(lower_pos, 0)
        assert forward - even == even - backward == 10
    assert not allowed
    values = {}
    half = bounds["half"]
    low, high = bounds["reduction"]["0"]
    for s, a, b, gain in item["rate_and_odd_x1e11_and_gain"]:
        # Mix the fully shifted and unchanged terminal histories by 1 in 2000.
        direct = F(10, 9)
        pos = (1999 * F(a, 10**11) + F(a, 10**11) + direct) / 2000
        neg = (1999 * F(b, 10**11) + F(b, 10**11) - direct) / 2000
        response = 1000 * (pos - neg) / direct
        assert abs(float(response) - gain) < 6e-8
        if s < half[0]:
            assert 1 - response > high / 2
        elif s > half[1]:
            assert 1 - response < low / 2
        else:
            raise ValueError("Tested scale inside half bracket")
        if s in (0.5, 0.8):
            base = bounds["reduction"][str(F(str(s)))]
            assert base[0] - 0.0001 < 1 - response < base[1] + 0.0001
        values[str(s)] = gain
    assert set(values) == (
        {"0.5", "0.8"}
        if which == "both"
        else {"0.1", "0.2", "0.35", "0.5", "0.8", "1.2"}
    )
    return values


def other():
    records = json.loads((PRIOR / "records.json").read_bytes())
    ramps = json.loads((PRIOR / "ramps.json").read_bytes())
    assert ramps["empty_odd_colour_work_x9"] == [0, 10, 20]
    base = records["shift_energy_and_odd_work_x18"]
    guide = ramps["terminal_word_and_tag_work_x3"]
    output = []
    for j in (0, 1):
        # Extend the earlier activated lower comparison by one common slow rate.
        missing = [ramp.run(base, guide, j, n, 0.125, 0.1) for n in (32, 48)]
        x, y = [r["tag_tag_with_final_writer_colour"] for r in missing]
        assert max(abs(i[2] - k[2]) for i, k in zip(x, y)) < 20
        rows = missing[-1:] + [
            r for r in ramps["records"] if r["bias"] == j and r["spacing"] == 0.125
        ]
        values = {}
        for r in rows:
            a, b = r["tag_tag_with_final_writer_colour"]
            values[str(r["inverse_time"])] = round(
                1 + float(F(900 * (a[2] - b[2]), 10**11)), 7
            )
        output.append(
            dict(
                net_turn_class=j,
                half=lower(j)[0],
                slow_pair_x1e11=[r[2] for r in y],
                gain=values,
            )
        )
    return output


def run():
    table = json.loads(OUT.read_bytes())
    assert table["plan_sha256"] == [
        digest(HERE / k) for k in ("DESIGN.md", "MIXED_DESIGN.md")
    ]
    assert (
        table["manifest_sha256"]
        == json.loads((PRIOR / "records.json").read_bytes())["manifest_sha256"]
    )
    assert table["tag_charge_active_guard"] == [
        [i, x, i == 6] for i, x in enumerate([0, 1, 1, 1, 0, -3, -3])
    ]
    summary = {"input_sha256": digest(OUT), "lower": other()}
    for name in ("colour", "both"):
        limits = certify(name == "both")
        meter = table[name]
        report = gains(meter, limits, name)
        summary[name] = dict(
            **limits, measured_rate=clock(meter["beat"], limits["gap"]), gain=report
        )
    return summary


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(run(), indent=2))
